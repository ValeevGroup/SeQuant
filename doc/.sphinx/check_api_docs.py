"""Check the built HTML documentation against the API reference.

Usage: check_api_docs.py <HTML dir> <API page dir>

Fails if a C++ role on a page outside the API reference has no target: Sphinx
renders such a role as code without a link, and warns about it only in
nitpicky mode. Also lists, without failing, the entities that
generate_api.py wrote a directive for but that Sphinx's inventory lacks,
because Breathe or Sphinx could not render their declaration.

Reads only Sphinx's output (HTML and objects.inv), so that it does not depend
on the wording of Breathe's or Sphinx's warnings.
"""

import pathlib
import re
import sys
import zlib

# A C++ role renders as <code class="xref cpp ...">, inside <a> only when it
# resolved.
ROLE = re.compile(r'(<a class="reference internal"[^>]*>)?<code class="xref cpp[^"]*"[^>]*>(.*?)</code>', re.S)


def unresolved_roles(html_dir):
    for page in sorted(html_dir.rglob("*.html")):
        doc = page.relative_to(html_dir).as_posix()
        if doc.startswith(("api/", "_")) or doc in ("genindex.html", "search.html"):
            continue
        for m in ROLE.finditer(page.read_text(encoding="utf-8")):
            if not m.group(1):
                yield doc, re.sub(r"<[^>]+>", "", m.group(2)).strip()


def inventory_names(objects_inv):
    """The names of the C++ objects in a Sphinx objects.inv (version 2)."""
    data = objects_inv.read_bytes()
    header, _, compressed = data.partition(b"zlib.\n")
    if not header.startswith(b"# Sphinx inventory version 2"):
        sys.exit(f"check_api_docs.py: {objects_inv} is not a version 2 Sphinx inventory")
    names = set()
    for line in zlib.decompress(compressed).decode("utf-8").splitlines():
        # name domain:role priority uri display-name, where name may contain spaces
        m = re.match(r"(.+?)\s+cpp:\S+\s+-?\d+\s", line)
        if m:
            names.add(m.group(1))
    return names


def normalize(name):
    return re.sub(r"\s+", "", name)


def main(html_dir, api_dir):
    html_dir = pathlib.Path(html_dir)
    api_dir = pathlib.Path(api_dir)

    inventory = {normalize(n) for n in inventory_names(html_dir / "objects.inv")}
    declared = [line.split("\t") for line in (api_dir / "declared.txt").read_text(encoding="utf-8").splitlines()]
    missing = [names[0] for names in declared if not any(normalize(n) in inventory for n in names)]
    if missing:
        print(f"check_api_docs.py: {len(missing)} API entities not rendered:")
        print("".join(f"  {n}\n" for n in missing), end="")

    unresolved = list(unresolved_roles(html_dir))
    for doc, role in unresolved:
        print(f"check_api_docs.py: {doc}: unresolved C++ role {role}", file=sys.stderr)
    if unresolved:
        sys.exit(1)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
