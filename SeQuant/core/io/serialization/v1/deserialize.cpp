//
// Created by Robert Adam on 2023-09-20
//

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/serialization/serialization.hpp>
#include <SeQuant/core/io/serialization/v1/ast.hpp>
#include <SeQuant/core/io/serialization/v1/ast_conversions.hpp>
#include <SeQuant/core/io/serialization/v1/semantic_actions.hpp>
#include <SeQuant/core/space.hpp>

#define BOOST_SPIRIT_X3_UNICODE
#include <boost/core/demangle.hpp>
#include <boost/spirit/home/x3.hpp>
#include <boost/spirit/home/x3/support/utility/error_reporting.hpp>
#include <boost/variant.hpp>

#include <utf8/core.h>

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iterator>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace sequant::io::serialization::v1 {

namespace x3 = boost::spirit::x3;

namespace parse {

struct NumberRule;
struct VariableRule;
struct TensorRule;
struct PowerRule;
struct RealImagPartRule;
struct ProductRule;
struct SumRule;
struct ExprRule;
struct ResultExprRule;
struct IndexLabelRule;
struct ProtoLabelRule;
struct IndexRule;
struct IndexGroupRule;
struct SymmetrySpecRule;

// Types
x3::rule<NumberRule, ast::Number> number{"Number"};
x3::rule<VariableRule, ast::Variable> variable{"Variable"};
x3::rule<TensorRule, ast::Tensor> tensor{"Tensor"};
x3::rule<PowerRule, ast::Power> power{"Power"};
x3::rule<RealImagPartRule, ast::RealImagPart> real_imag_part{"RealImagPart"};

// Expression structure
x3::rule<ProductRule, ast::Product> product{"Product"};
x3::rule<SumRule, ast::Sum> sum{"Sum"};
x3::rule<ExprRule, ast::Sum> expr{"Expression"};
x3::rule<ResultExprRule, ast::ResultExpr> resultExpr{"ResultExpr"};

// Auxiliaries
x3::rule<struct NameRule, std::wstring> name{"Name"};
x3::rule<IndexLabelRule, ast::IndexLabel> index_label{"IndexLabel"};
x3::rule<ProtoLabelRule, ast::ProtoLabel> proto_label{"ProtoLabel"};
x3::rule<IndexRule, ast::Index> index{"Index"};
x3::rule<IndexGroupRule, ast::IndexGroups> index_groups{"IndexGroups"};
x3::rule<SymmetrySpecRule, ast::SymmetrySpec> symmetry_spec{"SymmetrySpec"};

auto to_char_type = [](auto c) {
  return static_cast<x3::unicode::char_type::char_type>(c);
};

// clang-format off
auto word_components = x3::unicode::alnum
                       | x3::char_('_') | x3::unicode::char_(L'⁔')
                       | x3::unicode::char_(to_char_type(0x0303)) // combining tilde
                       | x3::unicode::char_(to_char_type(0x0302)) // combining circumflex/hat
                       // Superscript and Subscript block
                       | (x3::unicode::char_(to_char_type(0x2070), to_char_type(0x209F)) - x3::unicode::unassigned)
                       // These are defined in the Latin-1 Supplement block and thus need to be listed explicitly
                       | x3::unicode::char_(L'¹') | x3::unicode::char_(L'²') | x3::unicode::char_(L'³')
                       // Arrow block
                       | (x3::unicode::char_(to_char_type(0x2190), to_char_type(0x21FF)) - x3::unicode::unassigned);
// the two core states are spelled as trailing marks of the name: `t⁺`,
// `t꙳`, `t⁺꙳` (either order). `⁺` is a Superscript-block character and
// thus already a word component; `꙳` is not, hence the explicit trailer
auto mark             = x3::unicode::char_(L'⁺') | x3::unicode::char_(L'꙳');
// A name begins with a letter, then can container letters, digits and
// underscores, but can not end with an underscore (to not confuse the parser
// with tensors á la t_{…}^{…}.
auto name_def         = x3::lexeme[
                            x3::unicode::alpha >> -( *(word_components >> &word_components) >> (word_components - '_') )
                                              >> *mark
                        ];

// an imaginary literal is a rational with an `i` abutting it: `2i`, `1/2i`,
// `-3i`. The `i` must follow with no space in between and must neither open a
// longer name, carry a state mark or an annotation of its own nor open a
// tensor's index groups, so a bare `i` is still a Variable, `2 i` is still a
// product of a number and a variable, `2i_1` is still `2` times the variable
// `i_1`, `2i꙳` is still `2` times `i꙳`, `2i:E` is still `2` times `i:E`, and
// `2i{a_1;i_1}` is still `2` times the tensor `i`
auto imaginary_mark   = x3::no_skip[x3::lit(L"i") >> !(word_components | mark | x3::unicode::char_(L'{') | x3::unicode::char_(L'^') | x3::unicode::char_(L':'))];

auto number_def       = x3::double_ >> -('/' >> x3::double_)
                        >> (imaginary_mark >> x3::attr(true) | x3::attr(false));

// a variable's one trait, its conjugation parity, is spelled as the one
// letter of an annotation: `z:E`, `z:O`, `z:N`. All that could continue the
// letter is taken with it -- name characters (`z:EN`) and, as in a tensor's
// annotation, a dash before a capital (`z:E-N`) -- so that the conversion
// reports a malformed annotation instead of the text being read as a product
// or a difference
auto variable_def     = x3::lexeme[
                            name >> -(':' >> x3::raw[x3::upper >> *(word_components | (x3::unicode::char_(L'-') >> x3::upper))])
                        ];

// letters, ⁺/⁻, combining diacritics (e.g. μ̃, f̌), arrows (e.g. ↑/↓) and
// primes (e.g. α')
auto base_key         = +(  x3::unicode::alpha | x3::unicode::char_(L'⁺') | x3::unicode::char_(L'⁻')
                          | x3::unicode::char_(to_char_type(0x0300), to_char_type(0x036F))
                          | (x3::unicode::char_(to_char_type(0x2190), to_char_type(0x21FF)) - x3::unicode::unassigned)
                          | x3::unicode::char_(L'\'')
                         );

auto index_label_def  = x3::lexeme[
                               base_key >> -x3::lit('_') >> x3::uint_
                        ];

// the basis instance suffix of a domain ("<protos;N>") or a domainless proto
// ("i_1<;3>"); overflow fails the parse rather than silently wrapping
auto inst              = x3::int_parser<IndexBasis::instance_type>();

auto proto_label_def   = index_label >> -('<' >> x3::lit(';') >> inst >> '>');

// a domain is <protos>, <protos;N> or <;N>; the empty domain <> is rejected
// in to_index
// an index in a slot may be preceded by the variance of the slot: ˄ (or ^)
// for a contravariant slot, ˅ (or _) for a covariant one
auto variance_mark    =   (x3::omit[x3::unicode::char_(to_char_type(0x02C4)) | x3::unicode::char_(to_char_type('^'))] >> x3::attr(ast::Index::contravariant))
                        | (x3::omit[x3::unicode::char_(to_char_type(0x02C5)) | x3::unicode::char_(to_char_type('_'))] >> x3::attr(ast::Index::covariant))
                        | x3::attr(ast::Index::unmarked);

auto index_def        = x3::lexeme[
                            variance_mark >> index_label >> -x3::skip['<' >> -(proto_label % ',') >> -(';' >> inst) >> '>']
                        ];

const std::vector<ast::Index> noIndices;
auto index_groups_def =   L"_{" > -(index % ',') > L"}^{" > -(index % ',')  > L"}" >> x3::attr(noIndices) >> x3::attr(false)
                        | L"^{" > -(index % ',') > L"}_{" > -(index % ',')  > L"}" >> x3::attr(noIndices) >> x3::attr(true)
                        |  '{'  > -(index % ',') > -( ';' > -(index % ',')) > -(';' > -(index % ','))     >  '}'  >> x3::attr(false);

auto symmetry_spec_def= x3::lexeme[
                         ':' >> x3::upper >> -('-' >> x3::upper) >> -('-' >> x3::upper) >> -('-' >> x3::upper)
                        ];

auto tensor_def       = x3::lexeme[
                            name >> x3::skip[index_groups] >> -(symmetry_spec)
                        ];

// TODO(power): per comments on PR #513, promote `^` to a binary operator (with higher precedence than *) and then reject unsupported cases while traversing the AST.
// Two forms are accepted: b^(e) and (b^(e))^*
auto power_core       = (('(' >> (number | tensor | variable) >> ')') | number | tensor | variable)
                        >> x3::lit(L"^") >> '(' >> number >> ')';
auto power_def        = (power_core >> x3::attr(false))
                        | ('(' >> power_core >> ')' >> x3::lit(L"^*") >> x3::attr(true));

// `Re[...]` / `Im[...]` wrap a whole expression, mirroring the LaTeX
// `\Re\left[...\right]` these nodes render as. The brackets are what keeps
// the spelling apart from a tensor (`Re{...}`) or a variable (`Re`) of the
// same name: neither admits a `[`, so the literal alone never commits and a
// name merely starting with `Re`/`Im` falls through to the nullary rules
auto real_imag_core   = (x3::lit(L"Re") >> x3::attr(false) | x3::lit(L"Im") >> x3::attr(true))
                        >> '[';
auto real_imag_part_def = real_imag_core > sum > ']';

auto nullary          = number | tensor | variable;

auto grouped          = real_imag_part | power | '(' > sum > ')' | nullary;

auto product_def      = grouped % -x3::lit('*');

auto first_addend     = (('-' >> x3::attr(-1) | -x3::lit('+') >> x3::attr(1)) >> product)[actions::process_addend{}];

auto addend           = (('+' >> x3::attr(1) | '-' >> x3::attr(-1)) > product)[actions::process_addend{}];

auto sum_def          = first_addend >> *addend;

auto expr_def         = -sum > x3::eoi;

auto resultExpr_def       = (tensor | variable) > (L'=' | x3::lit(L"->")) >> expr;
// clang-format on

BOOST_SPIRIT_DEFINE(name, number, variable, index_label, proto_label, index,
                    index_groups, tensor, power, real_imag_part, product, sum,
                    expr, symmetry_spec, resultExpr);

struct position_cache_tag;
struct error_handler_tag;

namespace helpers {

struct annotate_position {
  template <typename T, typename Iterator, typename Context>
  void on_success(const Iterator &first, const Iterator &last, T &ast,
                  const Context &ctx) {
    auto &position_cache =
        boost::spirit::x3::get<position_cache_tag>(ctx).get();
    position_cache.annotate(ast, first, last);
  }
};

struct error_handler {
  template <typename Iterator, typename Exception, typename Context>
  x3::error_handler_result on_error(const Iterator & /*first*/,
                                    const Iterator & /*last*/,
                                    const Exception &e, const Context &ctx) {
    auto &error_handler = x3::get<error_handler_tag>(ctx).get();
    error_handler(e.where(), boost::core::demangle(e.which().data()));
    return x3::error_handler_result::fail;
  }
};

}  // namespace helpers

struct NumberRule : helpers::annotate_position, helpers::error_handler {};
struct VariableRule : helpers::annotate_position, helpers::error_handler {};
struct TensorRule : helpers::annotate_position, helpers::error_handler {};
struct PowerRule : helpers::annotate_position, helpers::error_handler {};
struct RealImagPartRule : helpers::annotate_position, helpers::error_handler {};
struct ProductRule : helpers::annotate_position, helpers::error_handler {};
struct SumRule : helpers::annotate_position, helpers::error_handler {};
struct ExprRule : helpers::annotate_position, helpers::error_handler {};
struct ResultRule : helpers::annotate_position, helpers::error_handler {};
struct IndexLabelRule : helpers::annotate_position, helpers::error_handler {};
struct ProtoLabelRule : helpers::annotate_position, helpers::error_handler {};
struct IndexRule : helpers::annotate_position, helpers::error_handler {};
struct IndexGroupRule : helpers::annotate_position, helpers::error_handler {};
struct SymmetrySpecRule : helpers::annotate_position, helpers::error_handler {};

template <typename Iterator>
struct ErrorHandler {
  Iterator begin;

  ErrorHandler(Iterator begin) : begin(std::move(begin)) {}

  void operator()(Iterator where, std::string expected) const {
    std::size_t offset = std::distance(begin, where);
    throw SerializationError(offset, 1,
                             std::string("Parse failure at offset ") +
                                 std::to_string(offset) + ": expected " +
                                 expected);
  }
};

template <typename AST, typename StartRule, typename PositionCache>
AST parse(const StartRule &start, std::wstring_view input,
          PositionCache &positions) {
  using iterator_type = decltype(input)::iterator;

  ErrorHandler<iterator_type> error_handler(input.begin());

  AST ast;

  const auto parser = x3::with<error_handler_tag>(std::ref(
      error_handler))[x3::with<position_cache_tag>(std::ref(positions))[start]];

  auto begin = input.begin();
  try {
    bool success =
        x3::phrase_parse(begin, input.end(), parser, x3::unicode::space, ast);

    if (!success) {
      // Normally, this shouldn't happen as any error should itself throw a
      // SerializationError already
      throw SerializationError(
          0, input.size(), "Parsing was unsuccessful for an unknown reason");
    }
    if (begin != input.end()) {
      // This should also not happen as the parser requires matching EOI
      throw SerializationError(std::distance(input.begin(), begin),
                               std::distance(begin, input.end()),
                               "Couldn't parse the entire input");
    }
  } catch ([[maybe_unused]] const boost::spirit::x3::expectation_failure<
           iterator_type> &e) {
    // std::wcout << "Caught expectation_failure\nwhere: " << e.where()
    //           << "\nwhat: " << e.what() << "\nwhich: " << e.which().data()
    //           << std::endl;
    throw;
  }

  return ast;
}

}  // namespace parse

bool is_base_key(std::wstring_view label) {
  auto begin = label.begin();
  return x3::parse(begin, label.end(), parse::base_key) && begin == label.end();
}

transform::DefaultSymmetries to_default_symms(
    const DeserializationOptions &options) {
  // unspecified symmetries default to the active Context's; the Hermiticity is
  // resolved against each tensor's base_field downstream, as in the Tensor ctor
  const Context &ctx = get_default_context();
  transform::DefaultSymmetries symms{ctx.deserialization_symmetry(),
                                     ctx.deserialization_hermiticity(),
                                     ctx.deserialization_column_symmetry()};

  if (options.def_perm_symm.has_value()) {
    std::get<0>(symms) = options.def_perm_symm.value();
  }
  if (options.def_braket_symm.has_value()) {
    std::get<1>(symms) = options.def_braket_symm.value();
  }
  if (options.def_col_symm.has_value()) {
    std::get<2>(symms) = options.def_col_symm.value();
  }
  if (std::get<0>(symms) != Symmetry::Nonsymm) {
    // antisymmetry/symmetric bra and ket imply particle symmetry
    std::get<2>(symms) = ColumnSymmetry::Symm;
  }

  return symms;
}

#define SEQUANT_DESERIALIZATION_SPECIALIZATION(ExprType, StartRule, ASTType, \
                                               transformFunc)                \
  template <>                                                                \
  ExprType from_string<ExprType>(std::wstring_view input,                    \
                                 const DeserializationOptions &options) {    \
    using iterator_type = decltype(input)::iterator;                         \
    x3::position_cache<std::vector<iterator_type>> positions(input.begin(),  \
                                                             input.end());   \
    auto ast = parse::parse<ASTType>(StartRule, input, positions);           \
                                                                             \
    return transformFunc(ast, positions, input.begin(),                      \
                         to_default_symms(options));                         \
  }

SEQUANT_DESERIALIZATION_SPECIALIZATION(ResultExpr, parse::resultExpr,
                                       ast::ResultExpr,
                                       transform::ast_to_result)
SEQUANT_DESERIALIZATION_SPECIALIZATION(ExprPtr, parse::expr, ast::Sum,
                                       transform::ast_to_expr)

namespace {
/// @return @p input converted to a wide string
/// @throw SerializationError if @p input is not valid UTF-8
std::wstring utf8_input(std::string_view input) {
  if (auto it = utf8::find_invalid(input.begin(), input.end());
      it != input.end()) {
    // offsets are positions in the wide string that is parsed
    const auto offset = toUtf16(input.substr(0, it - input.begin())).size();
    throw SerializationError(offset, 1, "Input is not valid UTF-8");
  }
  return toUtf16(input);
}
}  // namespace

template <>
ResultExpr from_string<ResultExpr>(std::string_view input,
                                   const DeserializationOptions &options) {
  return v1::from_string<ResultExpr>(utf8_input(input), options);
}
template <>
ExprPtr from_string<ExprPtr>(std::string_view input,
                             const DeserializationOptions &options) {
  return v1::from_string<ExprPtr>(utf8_input(input), options);
}

}  // namespace sequant::io::serialization::v1
