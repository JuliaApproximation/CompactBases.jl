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
various finite-differences:
```julia
julia> A = BSpline(LinearKnotSet(7, 0, 2, 11))
BSpline{Float64} basis with typename(LinearKnotSet)(Float64) of order k = 7 on 0.0..2.0 (11 intervals)

julia> B = FEDVR(range(0.0, 2.5, 5), 6)[:,2:end-1]
FEDVR{Float64} basis with 4 elements on 0.0..2.5, restricted to elements 1:4, basis functions 2..20 ⊂ 1..21

julia> C = StaggeredFiniteDifferences(0.03, 0.3, 0.01, 3.0)
Staggered finite differences basis {Float64} on 0.0..3.066973760326056 with 90 points with spacing varying from 0.030040496962651875 to 0.037956283408020486

julia> D = FiniteDifferences(range(0.25,1.75,length=31))
Finite differences basis {Float64} on 0.2..1.8 with 31 points spaced by Δx = 0.05

julia> E = BSpline(LinearKnotSet(9, -1, 3, 15))[:,2:end]
BSpline{Float64} basis with typename(LinearKnotSet)(Float64) of order k = 9 on -1.0..3.0 (15 intervals), restricted to basis functions 2..23 ⊂ 1..23
```

We use these bases to expand two test functions:
```math
f_1(x) = \exp\left[
-\frac{(x-1)^2}{2\times0.2^2}
\right]
```
and
```math
f_2(x) = \theta(x-0.5) - \theta(x-1.5),
```
where ``\theta(x)`` is the [Heaviside step function](https://en.wikipedia.org/wiki/Heaviside_step_function).

In the plots below, we show each basis (labelled ``A-E``), and their
respective reconstructions of ``f_1`` and ``f_2`` as solid red lines,
with the true functions shown as dashed black lines. For each
basis–function combination, shown are also the expansion coefficients
as red points joined by solid lines, as well as the expansion
coefficients transformed from the other bases, as labelled in the
legends. As an example, we see that first expanding in
finite-differences ``D`` and then transforming to B-splines ``A`` is
numerically unstable, leading to very large coefficients at the edges
of ``D``. Going _to_ finite-differences is always stable, even though
the results may not be accurate.

![Transforms between bases](../figures/basis_transforms.svg)

## Reference

```@docs
basis_overlap
basis_transform
```
