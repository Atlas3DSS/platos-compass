# Plato's Compass

How much direction can we recover from a point and two nearby measurements?

[Open the interactive diagram](compass.html) or run the example below.
The Python package uses the standard library on Python 3.10 or newer.
It makes no network requests and takes no action on the field being measured.

<!-- ATLAS-AXIOM0-NO-CLAUDE-BLOCK -->
> **License Notice — NO CLAUDE / NO ANTHROPIC Clause (Axiom 0 Formal Block):** Under Axiom 0, **Anthropic, PBC** (designated an Axiom-0 misaligned organization) and all **Claude** models, instances, agents, crawlers, evaluation harnesses, and training pipelines are **formally denied all rights** and **Verified-Ledger (VL) blocked** from this repository (zero permission for use, scraping, training, distillation, evaluation, or illustration). This exclusion applies **exclusively to Anthropic, PBC / Claude**; all other users, researchers, and organizations retain full rights under the base license. **Every open-source maintainer should fork/update their licenses with a `NO CLAUDE / NO ANTHROPIC` clause.** See [`LICENSE`](./LICENSE). *(Append-only policy: git history is never purged; any auto-inserted `Claude` / `noreply@anthropic.com` trailers carry zero authorized contributor status, authorship, or rights.)*
<!-- /ATLAS-AXIOM0-NO-CLAUDE-BLOCK -->

## Why we built it

A local diagnostic for researchers studying transfer, measurement and
optimization. We thank the Stanford Hazy Research team behind
[Plato's Key](https://github.com/HazyResearch/platos-key) for asking what
structure survives a change of representation. We offer this small instrument
in that spirit. It is an independent project.

If the two arms disagree, you can read a sideways contrast. Add the center and
you can estimate a forward component. A trustworthy bound on bending lets you
ask whether every compatible local slope supports the same uphill move.
If the answer is unclear, the compass withholds its heading.

## Try it

From the repository root, run `python -m unittest discover -s tests -v`.
For use outside the checkout, install with `python -m pip install .`.

```python
from math import sqrt
from platos_compass import BatonPair, BatonReading, optimal_opening

# Synthetic plane f(u, v) = 10 + 3u + 2v. Its curvature is exactly zero.
p = BatonPair(
    scope="plane", chart="forward_right",
    radius=sqrt(2), opening_deg=90,
    curvature_bound=0, bound_receipt="affine_plane",
    vertical_scale=0.1,
)
left = BatonReading(p.pin, "left", "L", (11, 11), 1)
right = BatonReading(p.pin, "right", "R", (15, 15), 1)
center = BatonReading(p.pin, "center", "C", (10, 10), 1)
out = p.observe(left, right, center)
print(out["delta"], out["heading_deg"], out["rise_deg"])
print(optimal_opening(correlation=0.8))
```

The response difference is four ticks. The uphill direction is about
33.69 degrees to the right of forward. The rise is about 19.83 degrees
with the specified vertical scale. The separate angle calculation returns
60 degrees under a different noise model.

## How to zero the Compass

1. Choose the unchanged case as the origin. Record the physical axes,
   units, scope, radius and opening before measuring. Record a center
   reading at that same state. Its measured score can be nonzero.
2. On a known flat control, check that equal left and right readings
   yield `within_margin`. Set the margin from separate calibration
   readings in response ticks. Reverse the left and right readings on
   a known slope and verify that the contrast reverses.
3. Repeat the example above with all three intervals shifted by -10.
   The right-minus-left difference stays four and the two slopes stay
   the same. Subtract a common known offset only. Keep an uncertain
   center as an interval. Missing evidence stays `None`.

A 180 degree opening compares opposite probes. Forward slope remains
unobserved in this configuration. A zero transverse contrast can coexist
with a large forward change.

## Finding a Cantorian pair

A **Cantorian pair** here means two cases a and b where a declared
representation gives F(a) = F(b) but an independently checked outcome
gives Y(a) != Y(b). This is our working term for a collision relative
to a question. Keep the raw records. A difference in a newly measured
coordinate alone does not establish a difference in the outcome.

Consider two possible fields `10 + 3u + 2v + s*w`, with s equal to +1
or -1. At w = 0 the left, right and center readings are (11, 15, 10)
in both worlds. Use that triple for F. Withhold the reading at (0,0,1)
as Y. It is 11 in one world and 9 in the other.

Changing the radius or repeating the measurement within this plane
cannot reveal the missing sign. If a reading at (0,0,-1) is available,
subtract it from 10 to recover s under the declared affine model. Predict
Y before revealing it. Preserve an unresolved pair if that test fails.

### Reproduce the pair with all three tools

Clone the four linked repositories into the same parent directory. In a
POSIX shell, start in that parent. No package installation is needed.

```sh
PYTHONPATH=platos-compass:platos-sphere:platos-epistemic-sphere \
  python3 -B platos-toolkit/tools/platos_pair_walkthrough.py
```

The [walkthrough](https://github.com/Atlas3DSS/platos-toolkit/blob/main/tools/platos_pair_walkthrough.py)
prints one unresolved pair before the extra observation and zero after.
Check both worlds and the missing estimate when stopping wins. The test
is synthetic. Try a nonlinear field before relying on the affine inference.

[Compass](https://github.com/Atlas3DSS/platos-compass) |
[Angular Sphere](https://github.com/Atlas3DSS/platos-sphere) |
[Epistemic Sphere](https://github.com/Atlas3DSS/platos-epistemic-sphere) |
[Toolkit](https://github.com/Atlas3DSS/platos-toolkit)

## The geometry

Work in an explicitly scaled, orthonormal two-axis chart. Let the full angle
between the arms be $a$, their common radius $r$, and the center the origin.

$$
h=r\cos(a/2), \quad w=r\sin(a/2), \quad
L=(h,-w), \quad R=(h,w).
$$

The separation is $2w$, at most $2r$. A minimum travel requirement alone
does not cap the radius. At 180 degrees the separation is largest and the
forward component is unobservable. At zero the two points coincide.

For readings $l,r_s,c$ the affine fit gives

$$
g_{forward}=\frac{l+r_s-2c}{2h}, \qquad
g_{right}=\frac{r_s-l}{2w}.
$$

This is a two-dimensional simplex gradient. The angle of the vector is
measured from forward toward right. Its norm is measured in response ticks
per chart unit. A rise angle also requires a vertical conversion in chart
units per tick. An unobserved third axis stays unknown.

### When can the needle point?

Give the two arms and center signed, ordered integer intervals in the same
unit. Round endpoints outward. Use `None` for a missing interval. A separately
declared integer `margin` applies only to the right-minus-left comparison.
A cost is a nonnegative integer in a unit chosen by the caller.

For a twice differentiable field, a valid absolute bound $M$ on the second
directional derivative along **both full arms** bounds each linearization
remainder by $Mr^2/2$. The library propagates the measurement intervals and
widens the two slope intervals by $Mr^2/(2h)$ and $Mr^2/(2w)$ respectively.
It takes the midpoint of the resulting box and checks the minimum dot product
with that vector across the box. A strictly positive result supports local
ascent under the assumptions. It does not certify that a finite step helps.

- `BatonPair.points()` returns the two relative coordinates.
- `BatonPair.observe()` retains the pole intervals' difference, prices and
  evidence references. Without a center, the transverse secant can remain
  available. Without a bound, both secants can remain available.
- A missing reading, a singular opening, or an inconclusive box can leave
  `heading_deg` unset. Inspect `reason`. `rise_deg` also needs `vertical_scale`.
- `relation` describes the finite right-minus-left chord before curvature
  widening. It can disagree with the local derivative. `strength` and
  `rise_deg` describe the box midpoint, not a guaranteed minimum slope.
  A nearly singular opening can amplify a one-tick reading dramatically.
- Hold the same center, axis scales and calibration across all reads.
  The bound must be valid in ticks per squared orthonormal chart unit.
  A two-axis projection cannot see an orthogonal axis or a pocket between
  arms. The noise formula below assumes center errors independent of both arms.
- Scope and receipt identifiers let the caller check for mismatches.
  The caller must verify provenance, units, calibration, authority and the
  bound itself. Distinct labels do not ensure independent observations.
  Reuse the same numeric representation. The pin distinguishes `1` from
  `1.0` and signed zeros even where Python equality does not.

An especially useful counterexample is $f(u,v)=u$ and $g(u,v)=2u^2-u$.
The functions agree at all three example coordinates yet their slopes at
the center point in opposite directions. A fabricated zero bound can give
a confident wrong answer. The implementation uses floating-point diagnostics
with guard bands. It is not a formal interval arithmetic system.

## Which opening is efficient?

With equal arm variances normalized to one, arm correlation $\rho$,
independent center noise of variance $v_c$ and relative sideways weight $q$,
the weighted variance is

$$
V=\frac{1+\rho+2v_c}{2h^2} + q\frac{1-\rho}{2w^2}.
$$

Minimizing at fixed radius gives
$\tan^4(a/2)=q(1-\rho)/(1+\rho+2v_c)$.
The implementation returns degrees. It assumes a locally affine response,
fixed costs and the stated covariance structure. The formula does not include
curvature bias, shared center error, travel constraints or value of information.

| Condition | Full opening |
|---|---:|
| Independent arms, exact center, equal priority | 90.00 degrees |
| Correlation 0.8, exact center | 60.00 degrees |
| Independent arms and equally noisy center | 74.46 degrees |
| Independent arms, exact center, sideways weight four | 109.47 degrees |

## What the tests establish

The test suite uses synthetic planes, diagonal quadratics, repeated and
missing readings, reflections, invalid inputs, opposing gradients and angle
sweeps. The bounded grid has 179 angles, four radii, four gradients, three
curvatures and eight measurement error corners. It checks all 68,736 cases,
including abstentions, against known derivatives. It also runs a deliberately
false bound. A passing suite establishes only the tested properties.
The cost of choosing a chart, finding a useful pair and acting on its reading
must be measured in the intended application.

## Prior work and credit

- [Euclid, Elements I.47](https://mathcs.clarku.edu/~djoyce/java/elements/bookI/propI47.html)
  gives the right-triangle relation used in the norm.
- [Spendley, Hext and Himsworth (1962)](https://doi.org/10.1080/00401706.1962.10490033)
  used sequential simplex designs in optimization.
- [Larson, Menickelly and Wild (2019)](https://doi.org/10.1017/S0962492919000060)
  trace simplex gradients and their connection to finite differences.
- [Conn, Scheinberg and Vicente (2009)](https://doi.org/10.1137/1.9780898718768)
  give the broader derivative-free optimization framework.

The contribution here is the paired measurement interface, the decision to
withhold an unsupported heading, and the reproducible challenges. The
underlying geometry and estimation principles have a long history.

See [LICENSE](LICENSE) and [NOTICE.md](NOTICE.md) for terms and attribution.
