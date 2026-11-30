"""Write the Breathe reST pages of the API reference from Doxygen XML.

Usage: generate_api.py <Doxygen XML dir> <output dir> <Breathe project>

Each entity is declared once, so that roles such as :class: resolve to a
single target:

- one page per class, struct and union not nested in another class (a nested
  class renders inside its enclosing class);
- one page per named namespace with its description and its free functions,
  enums, typedefs and variables, and one for the global namespace;
- one page per concept;
- one page per file, listing the classes it declares, and Doxygen's list of
  deprecated entities, so that the links of Doxygen comments to files and
  deprecations resolve.

The pages use only Breathe's documented directives. The output directory also
gets ``toctree.inc``, the toctree of the listing pages for the API reference
page to include, and ``declared.txt``, for check_api_docs.py: a line for each
entity the pages declare, with its qualified names separated by tabs (with and
without the inline namespaces it is in, either of which Breathe may use).
"""

import collections
import pathlib
import re
import sys
import xml.etree.ElementTree as ET

CLASS_KINDS = ("class", "struct", "union")
MEMBER_DIRECTIVES = {
    "function": "doxygenfunction",
    "enum": "doxygenenum",
    "typedef": "doxygentypedef",
    "variable": "doxygenvariable",
}
# With these options the page of a class also renders its public and protected
# nested classes; see rendered_by_outer in main().
CLASS_OPTIONS = ("members", "protected-members", "undoc-members")
# The listing pages, in the order of the API reference's toctree
LISTINGS = ("namespaces", "classes", "concepts", "files")


def heading(title):
    return f"{title}\n{'=' * (len(title) + 2)}\n\n"


def escape(text):
    return text.replace("\\", "\\\\").replace("<", "\\<")


def directive(name, target, project, options=()):
    lines = [f".. {name}:: {target}", f"   :project: {project}"]
    lines += [f"   :{o}:" for o in options]
    return "\n".join(lines) + "\n\n"


def text(element):
    """All text of ``element``, including that after its child elements."""
    return "".join(element.itertext()).strip() if element is not None else ""


def parameter_list(argsstring):
    """The parameter list of a Doxygen argsstring with its cv- and
    ref-qualifiers, which is what Breathe needs to pick an overload."""
    depth = 0
    for i, c in enumerate(argsstring):
        if c in "(<[{":
            depth += 1
        elif c in ")>]}":
            depth -= 1
            if depth == 0 and c == ")":
                quals = re.match(r"(\s*(const|volatile|&&|&))*", argsstring[i + 1 :])
                return argsstring[: i + 1] + quals.group(0)
    return argsstring


def compounds(index):
    """(kind, name, refid) of each compound. A compound that a
    using-declaration brings into another scope is listed under both names;
    keep the longer, fully qualified one."""
    by_refid = {}
    for c in index.findall("compound"):
        name = c.findtext("name")
        if len(name) > len(by_refid.get(c.get("refid"), ("", ""))[1]):
            by_refid[c.get("refid")] = (c.get("kind"), name)
    return [(kind, name, refid) for refid, (kind, name) in by_refid.items()]


class Skipped:
    """Members left out of the pages, reported on stderr."""

    def __init__(self):
        self.names = collections.defaultdict(set)

    def add(self, reason, name):
        self.names[reason].add(name)

    def report(self):
        for reason, names in sorted(self.names.items()):
            print(f"generate_api.py: skipped {len(names)} {reason}:", file=sys.stderr)
            print("".join(f"  {n}\n" for n in sorted(names)), end="", file=sys.stderr)


def page_members(memberdefs, scope, skipped):
    """The members of namespace ``scope`` ("" for the global namespace) that
    get a directive, each once. Left out are:

    - non-public members;
    - members of an inline namespace, which Doxygen also lists in the
      enclosing namespace; they go on the page of their own namespace;
    - functions without a type, which are macro invocations that Doxygen
      reads as functions;
    - explicit specializations with "::" in their template arguments, which
      Breathe cannot look up since it splits the name at every "::".
    """
    members = {}
    for m in memberdefs:
        name = m.findtext("name")
        qualified = f"{scope}::{name}" if scope else name
        if m.get("kind") not in MEMBER_DIRECTIVES or m.get("prot") != "public":
            continue
        if scope and m.find("qualifiedname") is None:
            sys.exit(f"generate_api.py: {qualified} has no <qualifiedname> in the Doxygen XML")
        # members at global scope have no qualifiedname
        if m.findtext("qualifiedname", name) != qualified:
            continue
        if m.get("kind") == "function" and not text(m.find("type")):
            skipped.add("macro invocations read as functions", qualified)
        elif "<" in name and "::" in name and not name.startswith("operator"):
            skipped.add("specializations with '::' in their template arguments", qualified)
        else:
            # Doxygen lists a member once per declaration of it
            members.setdefault(m.get("id"), m)
    return list(members.values())


def namespace_page(name, title, memberdefs, project, skipped):
    """The page of namespace ``name`` ("" for the global namespace) and the
    qualified names it declares."""
    members = page_members(memberdefs, name, skipped)
    if not name and not members:
        return None, []
    overloads = collections.Counter(m.findtext("name") for m in members if m.get("kind") == "function")
    body = heading(title)
    if name:
        # declares the label of the namespace that Doxygen comments link to
        body += directive("doxygennamespace", name, project, ("desc-only",))
    targets = []
    for m in members:
        member = m.findtext("name")
        target = f"{name}::{member}" if name else member
        if m.get("kind") == "function" and overloads[member] > 1:
            # Overloads that differ only in their template parameters have the
            # same parameter list, so Breathe cannot tell them apart; declare
            # the first one only
            target += parameter_list(m.findtext("argsstring") or "")
        if target in targets:
            continue
        targets.append(target)
        body += directive(MEMBER_DIRECTIVES[m.get("kind")], target, project)
    return body, sorted({t.partition("(")[0] for t in targets})


def file_page(refid, compounddef, class_docs):
    """The path of a file and its page, which has the label that Doxygen
    comments link to and links to the pages of the classes the file declares
    (``class_docs``: refid -> (name, docname) of each class page)."""
    path = compounddef.find("location").get("file")
    classes = [class_docs[c.get("refid")] for c in compounddef.iterfind("innerclass") if c.get("refid") in class_docs]
    body = f".. _{refid}:\n\n" + heading(f"File {path}")
    if classes:
        body += "Classes declared in this file:\n\n"
        # links to their pages, since a C++ role from outside the class's
        # scope does not resolve the name of every class
        body += "".join(f"- :doc:`{escape(name)} </api/{doc}>`\n" for name, doc in classes)
    return path, body


def main(xml_dir, out_dir, project):
    xml_dir = pathlib.Path(xml_dir)
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    all_compounds = compounds(ET.parse(xml_dir / "index.xml").getroot())

    def compounddef(refid):
        return ET.parse(xml_dir / f"{refid}.xml").getroot().find("compounddef")

    def write(doc, body, orphan=True):
        path = out_dir / f"{doc}.rst"
        path.parent.mkdir(parents=True, exist_ok=True)
        # Entity pages are linked from their listing instead of a toctree,
        # which keeps them out of the sidebar repeated on every page.
        path.write_text((":orphan:\n\n" if orphan else "") + body, encoding="utf-8")

    # Nested classes that the page of their enclosing class renders (see
    # CLASS_OPTIONS); private ones get a page of their own.
    rendered_by_outer = {
        inner.get("refid")
        for kind, _, refid in all_compounds
        if kind in CLASS_KINDS
        for inner in compounddef(refid).iterfind("innerclass")
        if inner.get("prot") != "private"
    }

    inline_namespaces = {
        name for kind, name, refid in all_compounds if kind == "namespace" and compounddef(refid).get("inline") == "yes"
    }

    def spellings(name):
        """``name``, and ``name`` without the inline namespaces it is in"""
        scopes = name.split("::")
        visible = [s for i, s in enumerate(scopes) if "::".join(scopes[: i + 1]) not in inline_namespaces]
        return sorted({name, "::".join(visible)})

    class_docs = {
        refid: (name, f"{kind}/{refid}")
        for kind, name, refid in all_compounds
        if kind in CLASS_KINDS and refid not in rendered_by_outer and "@" not in name
    }

    skipped = Skipped()
    listings = {listing: [] for listing in LISTINGS}  # -> [(title, docname)]
    toctree = list(LISTINGS)
    declared = set()
    global_members = []
    for kind, name, refid in all_compounds:
        if "@" in name:  # anonymous namespace
            continue
        if refid in class_docs:
            doc = class_docs[refid][1]
            write(doc, heading(f"{kind.capitalize()} {name}") + directive(f"doxygen{kind}", name, project, CLASS_OPTIONS))
            listings["classes"].append((name, doc))
            declared.add(name)
        elif kind == "concept":
            doc = f"concept/{refid}"
            write(doc, heading(f"Concept {name}") + directive("doxygenconcept", name, project))
            listings["concepts"].append((name, doc))
            declared.add(name)
        elif kind == "namespace":
            members = compounddef(refid).iterfind("sectiondef/memberdef")
            body, names = namespace_page(name, f"Namespace {name}", members, project, skipped)
            doc = f"namespace/{refid}"
            write(doc, body)
            listings["namespaces"].append((name, doc))
            declared.update(names)
        elif kind == "file":
            file = compounddef(refid)
            global_members.extend(file.iterfind("sectiondef/memberdef"))
            path, body = file_page(refid, file, class_docs)
            doc = f"file/{refid}"
            write(doc, body)
            listings["files"].append((path, doc))
        elif kind == "page" and name == "deprecated":
            write("deprecated", heading("Deprecated") + directive("doxygenpage", name, project), orphan=False)
            toctree.append("deprecated")
    body, names = namespace_page("", "Global namespace", global_members, project, skipped)
    if body:
        write("namespace/global", body)
        listings["namespaces"].append(("(global)", "namespace/global"))
        declared.update(names)

    for listing, entries in listings.items():
        page = heading(listing.capitalize())
        # an unescaped "<" in the link text would start the link target
        page += "".join(f"- :doc:`{escape(title)} <{doc}>`\n" for title, doc in sorted(entries))
        (out_dir / f"{listing}.rst").write_text(page, encoding="utf-8")
    entries = "".join(f"   api/{doc}\n" for doc in toctree)
    (out_dir / "toctree.inc").write_text(f".. toctree::\n   :maxdepth: 1\n\n{entries}", encoding="utf-8")
    lines = ("\t".join(spellings(n)) + "\n" for n in sorted(declared))
    (out_dir / "declared.txt").write_text("".join(lines), encoding="utf-8")
    skipped.report()


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
