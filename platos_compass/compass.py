"""Two-arm finite differences with interval observations in a local chart.

All directions are uphill. The host supplies the units, a common anchor and
the provenance of any bound on the second directional derivatives. The
readout is diagnostic and never modifies the caller's model.
"""

from dataclasses import dataclass
from hashlib import sha256
import json
import math
import re
import sys

SCHEMA = "platos_compass.v1"


def _key(value):
    """Accept an opaque local identifier, with no embedded path."""
    if type(value) is not str or not re.fullmatch(
        r"[a-zA-Z0-9][a-zA-Z0-9_.-]{0,95}", value
    ):
        raise ValueError("expected an opaque local key")


def _real(x):
    """Keep all intermediate arithmetic within float range."""
    if type(x) not in (int, float) or abs(x) > 1e100 or not math.isfinite(x):
        raise ValueError("finite chart value required")


def optimal_opening(*, correlation=0.0, center_variance=0.0, side_weight=1.0):
    """Return the full opening in degrees for minimum weighted variance.

    Assume a locally affine score, fixed radius, equal nonzero arm noise
    variances, and independent center noise. Express center variance in
    units of one arm's variance. Unsafe at singular covariance limits.
    """
    for x in (correlation, center_variance, side_weight):
        _real(x)
    if not -1 < correlation < 1 or center_variance < 0 or side_weight <= 0:
        raise ValueError("invalid covariance or weight")
    ratio = (
        side_weight
        * (1 - correlation)
        / (1 + correlation + 2 * center_variance)
    )
    angle = 2 * math.degrees(math.atan(ratio**0.25))
    if not 1e-7 < angle < 180 - 1e-7:
        raise ValueError("opening too close to a singular limit")
    return angle


@dataclass(frozen=True)
class BatonReading:
    """A signed interval in integer ticks, or None for an unavailable read."""

    pin: str
    side: str
    receipt: str
    interval: tuple[int, int] | None
    price: int

    def __post_init__(self):
        """Reject ambiguous units, malformed keys and reversed bounds."""
        for v in (self.pin, self.side, self.receipt):
            _key(v)
        if not re.fullmatch("[a-f0-9]{64}", self.pin) or self.side not in (
            "left",
            "right",
            "center",
        ):
            raise ValueError("invalid reading binding")
        if type(self.price) is not int or not 0 <= self.price < 2**62:
            raise ValueError("integer price required")
        if self.interval is not None:
            a = self.interval
            if (
                type(a) is not tuple
                or len(a) != 2
                or any(type(x) is not int or abs(x) >= 2**50 for x in a)
                or a[1] < a[0]
            ):
                raise ValueError("use ordered integer tick bounds")


@dataclass(frozen=True)
class BatonPair:
    """Symmetric left and right probes around the forward axis.

    The local frame is (forward, right). Radius and opening refer to the
    normalized input chart. A curvature bound applies along both whole
    segments and is measured in response ticks per squared chart unit.
    """

    scope: str
    chart: str
    radius: float
    opening_deg: float
    margin: int = 0
    curvature_bound: float | None = None
    bound_receipt: str | None = None
    vertical_scale: float | None = None

    def __post_init__(self):
        """Check finiteness, numerical limits and the bound reference."""
        _key(self.scope)
        _key(self.chart)
        _real(self.radius)
        _real(self.opening_deg)
        if (
            not 1e-12 <= self.radius <= 1e12
            or not 0 <= self.opening_deg <= 180
        ):
            raise ValueError("outside numerical chart")
        if type(self.margin) is not int or not 0 <= self.margin < 2**50:
            raise ValueError("invalid difference tolerance")
        if self.curvature_bound is not None:
            _real(self.curvature_bound)
            _key(self.bound_receipt)
            if self.curvature_bound < 0:
                raise ValueError("nonnegative bound required")
        elif self.bound_receipt is not None:
            raise ValueError("bound missing")
        if self.vertical_scale is not None:
            _real(self.vertical_scale)
            if self.vertical_scale <= 0:
                raise ValueError("positive scale required")

    @property
    def pin(self):
        """Identify this exact plan. This is not evidence of provenance."""
        body = (
            SCHEMA,
            tuple((k, getattr(self, k)) for k in self.__dataclass_fields__),
        )
        return sha256(
            json.dumps(body, separators=(",", ":")).encode()
        ).hexdigest()

    def points(self):
        """Return local left and right points, relative to the center."""
        # Avoid subtracting nearly equal angles inside cos near 90 degrees.
        f = self.radius * math.sin(math.radians((180 - self.opening_deg) / 2))
        s = self.radius * math.sin(math.radians(self.opening_deg / 2))
        return (f, -s), (f, s)

    def observe(self, left, right, center=None):
        """Report the transverse contrast, secants and optional heading.

        All supplied costs count, including those of missing observations.
        The heading, if present, is for a two-dimensional projection only.
        The returned box is a conservative numerical diagnostic; it is not
        formally verified interval arithmetic.
        """
        rows = [left, right] + ([] if center is None else [center])
        pin = self.pin
        for r, side in zip(rows, ("left", "right", "center")):
            if type(r) is not BatonReading or r.pin != pin or r.side != side:
                raise ValueError("scope or side mismatch")
        if len({r.receipt for r in rows}) != len(rows):
            raise ValueError("duplicate receipt")
        f, s = self.points()[1]
        out = dict(
            schema=SCHEMA,
            pin=pin,
            reads=[r.receipt for r in rows],
            spent=sum(r.price for r in rows),
            separation=2 * s,
            relation="unknown",
            delta=None,
            side_slope=None,
            forward_slope=None,
            gradient_box=None,
            heading_deg=None,
            rise_deg=None,
            strength=None,
            reason="missing_pole",
            live_activation=False,
        )
        if left.interval is None or right.interval is None:
            return out
        l0, l1 = left.interval
        r0, r1 = right.interval
        lo, hi = r0 - l1, r1 - l0
        out["delta"] = (lo, hi)
        if s <= self.radius * 1e-10:
            out["reason"] = "collapsed_or_ill_conditioned"
            return out
        m = self.margin
        if lo > m:
            out["relation"] = "right"
        elif hi < -m:
            out["relation"] = "left"
        elif lo >= -m and hi <= m:
            out["relation"] = "within_margin"
        out["side_slope"] = (lo / (2 * s), hi / (2 * s))
        if f <= self.radius * 1e-10:
            out["reason"] = "opposite_or_ill_conditioned"
            return out
        if center is None or center.interval is None:
            out["reason"] = "missing_center"
            return out
        c0, c1 = center.interval
        front = ((l0 + r0 - 2 * c1) / (2 * f), (l1 + r1 - 2 * c0) / (2 * f))
        out["forward_slope"] = front
        if self.curvature_bound is None:
            out["reason"] = "secants_only"
            return out
        rem = self.curvature_bound * self.radius**2 / 2

        def widen(bounds, arm):
            """Expand for Taylor remainder and float roundoff."""
            spread = rem / arm
            scale = max(abs(bounds[0]), abs(bounds[1]), spread)
            pad = spread + 64 * sys.float_info.epsilon * scale
            return bounds[0] - pad, bounds[1] + pad

        g = widen(front, f)
        h = widen(out["side_slope"], s)
        out["gradient_box"] = (g, h)
        if g[0] <= 0 <= g[1] and h[0] <= 0 <= h[1]:
            out["reason"] = "zero_in_box"
            return out
        # Check the least dot product over the enclosing rectangle.
        x, y = sum(g) / 2, sum(h) / 2
        u, v = min(x * g[0], x * g[1]), min(y * h[0], y * h[1])
        if u + v <= 32 * sys.float_info.epsilon * (abs(u) + abs(v)):
            out["reason"] = "uncertain_orientation"
            return out
        mag = math.hypot(x, y)
        out.update(
            reason="conditional_2d",
            heading_deg=math.degrees(math.atan2(y, x)),
            strength=mag,
        )
        if self.vertical_scale is not None:
            out["rise_deg"] = math.degrees(
                math.atan(mag * self.vertical_scale)
            )
        return out
