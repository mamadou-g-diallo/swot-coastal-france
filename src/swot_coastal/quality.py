"""Decoding of SWOT bit-flag quality variables.

SWOT L2 HR products describe their quality bits with CF ``flag_meanings`` and
``flag_masks`` attributes. Bit names follow a convention: ``*_suspect`` bits warn,
``*_degraded`` bits mark degraded data and ``*_bad`` / ``*_missing`` / large gaps mark
unusable data. The helpers below build a rejection mask from the bit names, so the
filter stays correct if bit positions change between product versions.
"""

from __future__ import annotations

import numpy as np

# Default PIXC geolocation_qual definition (product version D), used when
# attributes are not available (e.g. in unit tests).
GEOLOCATION_QUAL = {
    "layover_significant": 1, "phase_noise_suspect": 2, "phase_unwrapping_suspect": 4,
    "model_dry_tropo_cor_suspect": 8, "model_wet_tropo_cor_suspect": 16,
    "iono_cor_gim_ka_suspect": 32, "xovercal_suspect": 64, "suspect_karin_telem": 1024,
    "medium_phase_suspect": 4096, "tvp_suspect": 8192, "sc_event_suspect": 16384,
    "small_karin_gap": 32768, "specular_ringing_degraded": 524288,
    "model_dry_tropo_cor_missing": 1048576, "model_wet_tropo_cor_missing": 2097152,
    "iono_cor_gim_ka_missing": 4194304, "xovercal_missing": 8388608,
    "geolocation_is_from_refloc": 16777216, "no_geolocation_bad": 134217728,
    "medium_phase_bad": 268435456, "tvp_bad": 536870912, "sc_event_bad": 1073741824,
    "large_karin_gap": 2147483648,
}

REJECT_WORDS = ("bad", "degraded", "missing", "large_karin_gap", "refloc")


def flag_table(attrs: dict | None, default: dict | None = None) -> dict:
    """Return ``{bit_name: mask}`` from CF attributes (or ``default``)."""
    if attrs and "flag_meanings" in attrs and ("flag_masks" in attrs or "flag_values" in attrs):
        names = attrs["flag_meanings"]
        names = names.split() if isinstance(names, str) else " ".join(names).split()
        masks = attrs.get("flag_masks", attrs.get("flag_values"))
        masks = masks if isinstance(masks, list) else str(masks).split()
        return {n: int(m) for n, m in zip(names, masks)}
    return dict(default or {})


def reject_mask_bits(table: dict, extra=(), words=REJECT_WORDS) -> int:
    """OR of the bits whose name contains one of ``words`` (plus ``extra`` names)."""
    m = 0
    for name, bit in table.items():
        if any(w in name for w in words) or name in extra:
            m |= bit
    return m


def good(qual, table: dict, extra=(), words=REJECT_WORDS) -> np.ndarray:
    """Boolean array: True where no rejecting bit is set."""
    bits = reject_mask_bits(table, extra=extra, words=words)
    q = np.asarray(qual)
    q = np.where(np.isfinite(q), q, 2**32 - 1) if np.issubdtype(q.dtype, np.floating) else q
    return (q.astype(np.uint64) & np.uint64(bits)) == 0


def describe(qual, table: dict) -> dict:
    """Fraction of samples with each bit set (for quality reports)."""
    q = np.asarray(qual).astype(np.uint64)
    n = max(q.size, 1)
    return {name: float(((q & np.uint64(bit)) != 0).sum() / n) for name, bit in table.items()}
