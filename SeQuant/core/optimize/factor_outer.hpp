#ifndef SEQUANT_CORE_OPTIMIZE_FACTOR_OUTER_HPP
#define SEQUANT_CORE_OPTIMIZE_FACTOR_OUTER_HPP

#include <SeQuant/core/expr_fwd.hpp>
#include <SeQuant/core/expressions/expr_ptr.hpp>
#include <SeQuant/core/index.hpp>

#include <functional>
#include <span>

namespace sequant::opt {

/// Decides whether a set of factors of a term may become the summed inner part
/// of factor_shared_outer().
/// @param inner the candidate factors, all of them Tensor
/// @param boundary the indices through which they meet the rest of the term:
///        those of the indices of @p inner , proto-indices included, that also
///        occur in another factor of the term or are external to the term
using CutPredicate = std::function<bool(std::span<ExprPtr const> inner,
                                        std::span<Index const> boundary)>;

/// Makes the factor that stands for the sum of the inner parts of a group in
/// factor_shared_outer().
/// @param sum the Sum of the inner parts, with their scalars
/// @param boundary the indices of @p sum , proto-indices included, that also
///        occur in the outer part or are external to the terms, in the order
///        of Index
using SumFactorMaker =
    std::function<ExprPtr(ExprPtr const& sum, std::span<Index const> boundary)>;

/// @brief Rewrites the terms of a sum that differ only in an inner part as one
/// product of the shared outer part and the sum of the inner parts:
/// `Sum_k c_k O I_k -> O (Sum_k c_k I_k)`.
///
/// Each term is cut in two at most once. The candidates for its inner part are
/// the connected proper subsets of its factors (two factors are joined if they
/// share an index, proto-indices included) that @p accept admits; the largest
/// one is taken, and a term without an admissible candidate, with several
/// largest ones, or with more than 16 factors is left alone. Terms whose outer
/// parts are equal up to a renaming of the indices that are not external to
/// the term, and up to the symmetries of the tensors, form a group. A group is
/// emitted as a product of the outer factors and one Sum factor, whose
/// summands carry the scalars; equal inner parts are merged. A term that is
/// alone in its group is emitted as given, and a group that merging leaves
/// with one inner part is emitted as an ordinary product.
///
/// Only products of Tensor factors take part; every other summand is passed
/// through. The result does not depend on the order of the summands of @p sum
/// beyond the order of its own summands.
///
/// @param sum the expression to rewrite; returned as is unless it is a Sum
/// @param accept decides which sets of factors may be an inner part
/// @param make_factor if given, called once per group emitted with a sum of
///        inner parts; the factor it returns takes the place of the Sum
/// @return an expression of the same value (given that the factors made by
///         @p make_factor have the values of the sums they stand for);
///         @p sum is not modified
ExprPtr factor_shared_outer(ExprPtr const& sum, CutPredicate const& accept,
                            SumFactorMaker const& make_factor = {});

}  // namespace sequant::opt

#endif  // SEQUANT_CORE_OPTIMIZE_FACTOR_OUTER_HPP
