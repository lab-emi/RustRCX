//! Exact integer-DBU geometry primitives (`i64`).

use crate::{Error, Result};
use serde::{Deserialize, Serialize};

/// Axis-aligned rectangle in integer database units (DBU).
#[derive(
    Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
)]
#[serde(deny_unknown_fields)]
pub struct Rect {
    /// Lower X coordinate (DBU).
    pub lx: i64,
    /// Lower Y coordinate (DBU).
    pub ly: i64,
    /// Upper X coordinate (DBU).
    pub ux: i64,
    /// Upper Y coordinate (DBU).
    pub uy: i64,
}

impl Rect {
    /// Construct a new rectangle without checking validity.
    #[inline]
    #[must_use]
    pub const fn new(lx: i64, ly: i64, ux: i64, uy: i64) -> Self {
        Self { lx, ly, ux, uy }
    }

    /// Returns `true` when `lx <= ux` and `ly <= uy`.
    #[inline]
    #[must_use]
    pub const fn valid(self) -> bool {
        self.lx <= self.ux && self.ly <= self.uy
    }

    /// Returns `true` when `lx < ux` and `ly < uy` (strictly positive area).
    #[inline]
    #[must_use]
    pub const fn has_area(self) -> bool {
        self.lx < self.ux && self.ly < self.uy
    }

    /// Width along X in DBU (as `i128` to avoid overflow).
    #[inline]
    #[must_use]
    pub const fn width_i128(self) -> i128 {
        self.ux as i128 - self.lx as i128
    }

    /// Height along Y in DBU (as `i128` to avoid overflow).
    #[inline]
    #[must_use]
    pub const fn height_i128(self) -> i128 {
        self.uy as i128 - self.ly as i128
    }

    /// Width along X in DBU (clamped to `>= 0`).
    #[inline]
    #[must_use]
    pub const fn width(self) -> i64 {
        self.ux.saturating_sub(self.lx)
    }

    /// Height along Y in DBU (clamped to `>= 0`).
    #[inline]
    #[must_use]
    pub const fn height(self) -> i64 {
        self.uy.saturating_sub(self.ly)
    }

    /// Area in square DBU (0 for degenerate/invalid rectangles).
    #[inline]
    #[must_use]
    pub const fn area_u128(self) -> u128 {
        if self.lx < self.ux && self.ly < self.uy {
            (self.ux as i128 - self.lx as i128) as u128
                * (self.uy as i128 - self.ly as i128) as u128
        } else {
            0
        }
    }

    /// Strict interior overlap test.
    #[inline]
    #[must_use]
    pub const fn overlaps(self, other: Self) -> bool {
        self.lx < other.ux && other.lx < self.ux && self.ly < other.uy && other.ly < self.uy
    }

    /// Closed (touching or overlapping) intersection test.
    #[inline]
    #[must_use]
    pub const fn touches(self, other: Self) -> bool {
        self.lx <= other.ux && other.lx <= self.ux && self.ly <= other.uy && other.ly <= self.uy
    }

    /// Returns the strict intersection rectangle if positive-area overlap exists.
    #[inline]
    #[must_use]
    pub fn intersection(self, other: Self) -> Option<Self> {
        let lx = self.lx.max(other.lx);
        let ly = self.ly.max(other.ly);
        let ux = self.ux.min(other.ux);
        let uy = self.uy.min(other.uy);
        (lx < ux && ly < uy).then_some(Self { lx, ly, ux, uy })
    }

    /// Returns the bounding union of two rectangles.
    #[inline]
    #[must_use]
    pub fn union(self, other: Self) -> Self {
        Self {
            lx: self.lx.min(other.lx),
            ly: self.ly.min(other.ly),
            ux: self.ux.max(other.ux),
            uy: self.uy.max(other.uy),
        }
    }

    /// Returns the rectangle expanded by `margin` on all four sides (saturating).
    #[inline]
    #[must_use]
    pub const fn expanded(self, margin: i64) -> Self {
        Self {
            lx: self.lx.saturating_sub(margin),
            ly: self.ly.saturating_sub(margin),
            ux: self.ux.saturating_add(margin),
            uy: self.uy.saturating_add(margin),
        }
    }

    /// Returns `true` if point `p` lies inside or on the boundary of `self`.
    #[inline]
    #[must_use]
    pub const fn contains_point(self, p: [i64; 2]) -> bool {
        self.lx <= p[0] && p[0] <= self.ux && self.ly <= p[1] && p[1] <= self.uy
    }
}

/// Standard-cell / macro placement orientation.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Orientation {
    /// North (unrotated, unmirrored).
    #[default]
    N,
    /// Flipped South (mirrored across horizontal midline of cell height).
    FS,
}

/// Transform a local cell rectangle into world coordinates.
///
/// # Errors
/// Returns `Error::Invalid` when the input rectangle is invalid, height is non-positive,
/// or coordinate arithmetic overflows `i64`.
pub fn transform_rect(
    rect: Rect,
    x: i64,
    y: i64,
    height: i64,
    orientation: Orientation,
) -> Result<Rect> {
    if !rect.valid() || height <= 0 {
        return Err(Error::Invalid("invalid rectangle transform input".into()));
    }
    let (ly, uy) = match orientation {
        Orientation::N => (
            i128::from(y) + i128::from(rect.ly),
            i128::from(y) + i128::from(rect.uy),
        ),
        Orientation::FS => (
            i128::from(y) + i128::from(height) - i128::from(rect.uy),
            i128::from(y) + i128::from(height) - i128::from(rect.ly),
        ),
    };
    let convert = |v: i128| {
        i64::try_from(v).map_err(|_| Error::Invalid("rectangle transform overflow".into()))
    };
    Ok(Rect {
        lx: convert(i128::from(x) + i128::from(rect.lx))?,
        ly: convert(ly)?,
        ux: convert(i128::from(x) + i128::from(rect.ux))?,
        uy: convert(uy)?,
    })
}

/// Strict interior overlap predicate.
#[inline]
#[must_use]
pub const fn overlap(a: Rect, b: Rect) -> bool {
    a.overlaps(b)
}

/// Closed point-in-rectangle predicate.
#[inline]
#[must_use]
pub const fn contains(r: Rect, p: [i64; 2]) -> bool {
    r.contains_point(p)
}

/// Translate `rect` by integer offset `at` with overflow checks.
///
/// # Errors
/// Returns `Error::Invalid` if any translated coordinate overflows `i64`.
pub fn shifted(r: Rect, at: [i64; 2]) -> Result<Rect> {
    let convert =
        |v: i128| i64::try_from(v).map_err(|_| Error::Invalid("coordinate overflow".into()));
    Ok(Rect {
        lx: convert(i128::from(r.lx) + i128::from(at[0]))?,
        ly: convert(i128::from(r.ly) + i128::from(at[1]))?,
        ux: convert(i128::from(r.ux) + i128::from(at[0]))?,
        uy: convert(i128::from(r.uy) + i128::from(at[1]))?,
    })
}
