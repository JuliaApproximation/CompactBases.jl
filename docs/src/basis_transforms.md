# Transforms between different bases

Sometimes, we have a function ``f`` expanded over the basis functions
of one basis ``A``,
```math
f_A = A\vec{c}
```
and wish to re-express as an expansion over the
basis functions of another basis ``B``,
```math
f_B = B\vec{d}.
```
We thus want to solve ``f_A = f_B`` for ``\vec{d}``; this is very
easy, and follows the same reasoning as in [Solving
equations](@ref). We begin by projecting into the space ``B`` by using
the projector ``BB^H``:
```math
BB^HA\vec{c} =
BB^HB\vec{d}.
```
This has to hold for any ``B``, as long as the basis functions of
``B`` are linearly independent, and is then equivalent to
```math
B^HA\vec{c} =
B^HB\vec{d},
```
the solution of which is
```math
\vec{d} =
(B^HB)^{-1}
B^HA
\vec{c}
\defd
S_{BB}^{-1}
S_{BA}
\vec{c}.
```

[`basis_overlap`](@ref) computes ``S_{BA}=B^HA`` and
[`basis_transform`](@ref) the full transformation matrix
``(B^HB)^{-1}B^HA``; sometimes it may be desirable to perform the
transformation manually in two steps, since the combined matrix may be
dense whereas the constituents may be relatively sparse. For
orthogonal bases, ``B^HB`` is naturally diagonal.

There is no requirement that the two bases span the same intervals,
i.e. `axes(A,1)` and `axes(B,1)` need not be fully overlapping. Of
course, if they are fully disjoint, the transform matrix will be
zero. Additionally, some functions may not be well represented in a
particular basis, e.g. the step function is not well approximated by
B-splines (of order ``>1``), but poses no problem for
finite-differences, except at the discontinuity. To judge if a
transform is faithful thus amount to comparing the transformed
expansion coefficients with those obtained by expanding the function
in the target basis directly, instead of comparing reconstruction
errors.

## Examples

We will now illustrate transformation between B-splines, FEDVR, and
various finite-differences.

## Reference

```@docs
basis_overlap
basis_transform
```
