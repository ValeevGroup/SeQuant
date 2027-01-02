***
I/O
***
SeQuant provides different forms of I/O for its objects. Generally, they can be found in the :code:`sequant::io` namespace. Different formats live in
different sub-namespaces. E.g. :func:`sequant::io::latex::to_string` yields a LaTeX representation of the respective object.

.. note::
   Frequently used I/O functions also have shorthands that can be brought in by including the :file:`sequant/core/io/shorthands.hpp` header. These
   shorthands live directly in the :code:`sequant` namespace. The example from above could be achieved via :func:`sequant::to_latex` once that
   header is included.

LaTeX
=====

The relevant function is :func:`sequant::io::latex::to_string`. SeQuant provides support for `LaTeX <https://en.wikipedia.org/wiki/LaTeX>`_ conversion on most object types. If the shorthands
header is included, this functionality is also exposed as :func:`sequant::to_latex`.

The produced LaTeX code is not self-contained. It needs to be embedded in a suitable math environment. Furthermore, it assumes that the
`tensor <https://ctan.org/pkg/tensor>`_ has been loaded.

.. warning::
   Some objects also have a :func:`to_latex` member function. However, we don't provide any guarantees about which types do and they may also be
   removed in future SeQuant versions. Hence, you should always prefer using :func:`sequant::io::latex::to_string`.

.. note::
   The produced LaTeX code is typically not human-friendly (that is, hard to read) but should compile successfully once embedded in a suitable LaTeX
   document.



Formatting and streams
=========================

Include :file:`SeQuant/core/io/format.hpp` to print :class:`sequant::Expr`, its subclasses, :class:`sequant::ExprPtr`,
and :class:`sequant::ResultExpr` with ``std::format`` or stream insertion (``<<``). Both default to serialization and
support narrow and wide characters; narrow output is UTF-8. An empty ``ExprPtr`` produces an empty string in both modes
and with stream insertion, matching the LaTeX and serialization converters. Deserializing that empty string
returns an empty ``ExprPtr``.

The format specifier selects the representation: ``l`` or ``latex`` for LaTeX, and ``s`` or ``serialize`` for
serialization. An empty specifier selects serialization. These are the only supported specifiers;
apply string formatting to the rendered string if width, alignment, or precision is needed.

Stream insertion of :class:`sequant::Expr`, :class:`sequant::ExprPtr` and :class:`sequant::ResultExpr` produces
serialization. For explicit LaTeX, insert the result of :func:`sequant::io::latex::to_string` into a wide stream, or
use ``std::format`` with ``l`` or ``latex`` for a narrow string. Wide formatting is available with wide format strings.
The :doc:`expressions` examples demonstrate stream insertion and default formatting.

Formatting uses the existing LaTeX and serialization converters and preserves their limitations. In particular,
a custom expression's LaTeX output comes from its virtual ``to_latex()`` implementation; serialization requires
support in the serialization converter. Unsupported conversions propagate their exceptions.
:class:`sequant::mbpt::Operator` has no serialization, so print operators and expressions containing them with ``l``
or ``latex``. Unknown format specifiers are rejected during compile-time format-string checking, or with :class:`sequant::Exception` when
using runtime format strings with ``std::vformat``. That exception does not derive from ``std::format_error``, so a handler
for ``std::format_error`` alone does not catch it.


.. _io-Serialization:

Serialization
=============

SeQuant provides `serialization <https://en.wikipedia.org/wiki/Serialization>`_ support. This means that SeQuant objects can be transformed into some
intermediary storable format (*serialization*), which can later be converted back (*deserialization*) to yield the original SeQuant object.

Functions associated with this live in the :code:`sequant::io::serialization` namespace. At the moment, there is only a text format implemented via
:func:`to_string` and :func:`from_string`. More formats may be added at a later point. It is important to note that in order to work with C++'s
type system, :func:`from_string` is a template that takes in the type of object it is supposed to produce. The most important variants are
:func:`from_string<ExprPtr>` and :func:`from_string<ResultExpr>` where the former also allows to deserialize any :class:`Expr` subclass.
Depending on the used template type, the expected format of the input will change accordingly.

As SeQuant's capabilities develop over time, it can be necessary to adapt the syntax of the serialization format.
By default, the abovementioned functions will always adhere to the latest parse syntax specification. However, they can be
instructed to work with a different version by explicitly specifying a :class:`SerializationSyntax` when calling them or using one of the versioned
function calls.

.. warning::
   All syntax versions except :class:`SerializationSyntax::Latest` are considered deprecated. Support for them will remain available for some time but
   might get removed in future versions of SeQuant.

If the shorthands header is included, text-based serialization and deserialization is available as :func:`sequant::serialize` and
:func:`sequant::deserialize<T>`.


Customizations
--------------

The exact serialization format can be customized to some extend by providing :class:`SerializationOptions` and :class:`DeserializationOptions`
instances when calling the respective functions. Among other things, they allow for specification of a specific :class:`SerializationSyntax`. For an
overview of all customization options, please refer to the documentation of those classes in the API reference.

.. note::
   Typically, you should leave these at their defaults to yield the most reliable behavior.


SerializationSyntax
-------------------

We will loosely follow `EBNF <https://en.wikipedia.org/wiki/Extended_Backus%E2%80%93Naur_form>`_ syntax for specifying the rules of the grammar
describing the parse syntax. However, we don't define a full formal grammar here as minor details and precedence issues may be left out/simplified in
order to increase readability.

V1
^^

.. note::
   Known limitations:

   - No support for second-quantized (normal-ordered) operators
   - No support for representing operators (e.g. symmetrizers) explicitly
   - A number is a rational (or a floating-point value converted to one); there is no irrational or transcendental literal

.. table::
   :widths: auto

   ==============  ===============================================================  ===========================================
   Component       Rule                                                             Note
   ==============  ===============================================================  ===========================================
   Result          (Tensor | Variable) ('=' | '<-') Expression                     
   Expression      Sum?                                                            
   Sum             Product ( ('+' | '-') Product)*                                 
   Product         Nullary ( '*'? Nullary )*                                        Explict '*' use is optional
   Nullary         '(' Sum ')' | Number | Tensor | Variable | RealImagPart     
   RealImagPart    ('Re' | 'Im') '[' Sum ']'                                        Real/imaginary part of the wrapped expression
   Number          Rational 'i'?                                                    Integer, floating point or fraction; a trailing 'i' (no space) makes it imaginary
   Tensor          Name IndexGroup SymmetrySpec?                                   
   IndexGroup      | '{' IndexList? ( ';' IndexList? ( ';' IndexList? )? )? '}'     | Meaning is {<bra>;<ket>;<aux>}
                   | '^{' IndexList? '}_{' IndexList '}'                            | Meaning is ^{<ket>}_{<bra>} (no aux)
                   | '_{' IndexList? '}^{' IndexList '}'                            | Meaning is _{<bra>}^{<ket>} (no aux)
   IndexList       SlotIndex ( ',' SlotIndex )?
   SlotIndex       [˄^˅_]? Index                                                    The mark gives the variance of the slot: ˄ (or ^) contravariant, ˅ (or _) covariant; none if unspecified
   Index           BaseKey '_'? Integer IndexDomain?
   IndexDomain     '<' (ProtoLabel (',' ProtoLabel)*)? (';' Integer)? '>'           ';Integer' (signed, 32-bit) names a non-default index basis instance; absent when BaseKey is itself the label of a registered basis instance
   ProtoLabel      BaseKey '_'? Integer ( '<' ';' Integer '>' )?                    May carry only a domainless instance (no nested protos); same rule for a named basis
   BaseKey                                                                          Letters, ⁺, ⁻, combining diacritics, arrows (e.g. ↑, ↓) and primes; the base key of a registered IndexSpace or the label of a registered basis instance (IndexBasis::base_key())
   SymmetrySpec    ':' ( [ASN] ( '-' [SCNHA] ( '-' [SN] ( '-' [EON] )? )? )? )      :<Symmetry>-<BraKetSymmetry or Hermiticity>-<ColumnSymmetry>-<ConjugationParity>
   Variable        Name ( ':' [EON] )?                                              :<ConjugationParity>
   Name                                                                              Single word (may include Unicode chars)
   ==============  ===============================================================  ===========================================

A ``Number`` whose digits are immediately followed by ``i`` is imaginary: ``2i``, ``1/2i`` (which is *(1/2)i*, not *1/(2i)*), ``-3i``.
The ``i`` has to abut the digits and must not begin a longer name, so a bare ``i`` is an ordinary :class:`Variable <sequant::Variable>`,
``2 i`` is a product of a number and that variable, and ``2i_1`` is ``2`` times the variable ``i_1``. A general complex constant is
written as its real part plus (or minus) its imaginary one — ``1 + 2i``, ``1 - 2i`` — and is parenthesized wherever a factor is
expected, since juxtaposition binds tighter than ``+``: ``(1 + 2i) t{i_1;a_1}``. A purely real constant is spelled exactly as before.

The single-letter codes in ``SymmetrySpec`` abbreviate the corresponding enumerators, one letter per field: ``[ASN]`` is the tensor's
permutational :class:`Symmetry <sequant::Symmetry>` (``A`` = Antisymm, ``S`` = Symm, ``N`` = Nonsymm); ``[SCNHA]`` is either its
:class:`BraKetSymmetry <sequant::BraKetSymmetry>` (``S`` = Symm, ``C`` = Conjugate, ``N`` = Nonsymm) or its
:class:`Hermiticity <sequant::Hermiticity>` trait (``H`` = Hermitian, ``A`` = AntiHermitian), from which the bra-ket symmetry is derived
over the indices' basis; ``[SN]`` is its :class:`ColumnSymmetry <sequant::ColumnSymmetry>` (``S`` = Symm, ``N`` = Nonsymm — this field
has no Conjugate case); and the optional ``[EON]`` is its :class:`ConjugationParity <sequant::ConjugationParity>` (``E`` = Even,
``O`` = Odd, ``N`` = None), which the serializer writes only where the parser would not back-fill it. A tensor's trailing ``:A-C-S`` in
the example below therefore reads "antisymmetric, conjugate bra-ket symmetric, symmetric column"; a serializer writes the trait it holds,
so a Hermitian tensor comes back as ``:A-H-S``. A :class:`Variable <sequant::Variable>` has the parity alone, written as the one
letter: ``z:E`` is a real scalar, ``z:O`` an imaginary one, and a variable without an annotation is complex (``N``), which is how
the serializer writes it. A conjugation mark is reduced against the letter as it is read: ``r꙳:E`` is ``r``, and ``m꙳:O`` is ``-m``.
The result of a ``Result`` keeps the letter of its variable. As after a tensor's annotation, a ``-`` directly after the letter
continues the annotation where a capital letter follows, and a variable's may not be continued: write a difference as
``z:E - X``, with spaces.

``RealImagPart`` spells the :class:`RealPart <sequant::RealPart>` and :class:`ImagPart <sequant::ImagPart>` expression nodes, which
:func:`simplify() <sequant::simplify>` emits when it folds a pair of complex-conjugate summands (``A + A*`` becomes ``2 Re[A]``,
``A - A*`` becomes ``2i Im[A]``). The square brackets follow the LaTeX these nodes render as (``\Re\left[...\right]``) and are what
keeps the spelling apart from a tensor or a variable named ``Re``/``Im``: neither of those admits a ``[``, so ``Re{i_1;a_1}`` is a
tensor, ``Re`` alone is a variable, and only ``Re[`` opens a real part. Deserialization goes through the same eager composition rules
as the :func:`real_part() <sequant::real_part>` / :func:`imaginary_part() <sequant::imaginary_part>` builders, so ``Re[Re[x]]`` yields
``Re[x]``, ``Im[Re[x]]`` yields ``0``, and a real scalar prefactor hoists out of the brackets (``Re[1/2 x]`` yields ``1/2 Re[x]``).

The :enum:`variance <sequant::SlotVariance>` of a slot is written as a mark before the index in it: ``t{˄a_1;˅i_1}`` has a contravariant
bra slot and a covariant ket slot, and ``B{˄a_1,a_2;i_1}`` specifies the variance of its first bra slot only. The marks are ``˄`` (U+02C4)
and ``˅`` (U+02C5); ``^`` and ``_`` are read as the same. The indices of a normal operator are marked the
same way.

A power is written ``base^(exponent)``, e.g. ``D{i_1,i_2;a_1,a_2}^(-1)``; besides a number or a variable, the base may also be a tensor, which yields a
:class:`sequant::TensorPower`.

:func:`sequant::io::serialization::from_string<ExprPtr>` will start at rule :code:`Expression`, whereas
:func:`sequant::io::serialization::from_string<ResultExpr>` will start at :code:`Result`.


Examples
""""""""

The following parses a residual expression ``R1`` as a sum of four terms, the last one antisymmetric-bra-ket-symmetric-column (``:A-C-S``) and
scaled by the constant ``1/2``:

::

   R1{u1;i1} = f{u1;i1} - Ym1{u1;u2} f{u2;i1} - Ym1{u3;u2} * g{u1,u2;u3,i1} + 1/2 Ym2{u1,u4;u_2,u_3} g{u2,u3;u4,i1}:A-C-S

The following parses the real part of a fully contracted product, scaled by ``2`` -- the shape :func:`simplify() <sequant::simplify>`
leaves a folded conjugate pair in when the context's ``CanonicalizeOptions::fold_conjugate_pairs`` is on:

::

   2 Re[h{i_1;a_1} * t{a_1;i_1}]

The ``Im`` half of the same fold carries a purely imaginary coefficient:

::

   2i Im[h{i_1;a_1} * t{a_1;i_1}]
