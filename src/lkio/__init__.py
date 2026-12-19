"""lkio: Takes you from fits to DataSets"""

from __future__ import annotations

from pathlib import Path

from ._version import version as __version__
from .generic.generic_asdf import read_generic_asdf
from .generic.generic_fits import check_headers, read_generic, write_fits
from .generic.generic_hdulist import read_generic_hdulist
from .mission import mission_time as _time  # noqa: F401  (registers the bkjd/btjd astropy Time formats)
from .mission.mission_quality import KeplerQualityFlags, QualityFlags, TessQualityFlags
from .readers.diamante import read_diamante
from .readers.qlp import read_qlp
from .readers.spoc import read_spoc
from .readers.tpf import read_tpf

ROOTNAME = "lkv3"
PACKAGEDIR = Path(__file__).resolve().parent

__all__ = [
    "KeplerQualityFlags",
    "QualityFlags",
    "TessQualityFlags",
    "__version__",
    "check_headers",
    "read_diamante",
    "read_generic",
    "read_generic_asdf",
    "read_generic_hdulist",
    "read_qlp",
    "read_spoc",
    "read_tpf",
    "write_fits",
]
