from __future__ import annotations

from typing import TYPE_CHECKING, Any, Protocol
from warnings import warn

from ..generic import read_generic
from . import read_diamante, read_qlp, read_spoc, read_tpf

if TYPE_CHECKING:
    from pathlib import Path

    from astropy.io import fits
    from lkdata import DataSet

READERS_DICT = {
    "Unknown": read_generic,
    "KeplerTargetPixelFile": read_tpf,
    "TessTargetPixelFile": read_tpf,
    "KeplerLightCurve": read_spoc,
    "TessLightCurve": read_spoc,
    "K2SFF": read_generic,
    "EVEREST": read_generic,
    "K2SC": read_generic,
    "K2VARCAT": read_generic,
    "QLP": read_qlp,
    "GSFC-ELEANOR-LITE": read_generic,
    "PATHOS": read_generic,
    "TASOC": read_generic,
    "KEPSEISMIC": read_generic,
    "CDIPS": read_generic,
    "TGLC": read_generic,
    "TARS": read_generic,
    "Folded": read_spoc,
    "Diamante": read_diamante,
}


class Reader(Protocol):
    def __call__(
        self,
        file: str | Path | fits.HDUList,
        **kwargs: Any,
    ) -> list[dict[str, Any] | DataSet]: ...


def get_reader(
    filetype: str = "Unknown",
) -> Reader:
    """Get the reader function for the given filetype

    Parameters
    ----------
    filetype : str, default="Unknown"
        One of the keys in READERS_DICT.

    Returns
    -------
    Callable
        Defaults to read_generic if filetype is not recognized.
    """
    if filetype not in READERS_DICT:
        warn(
            f"Filetype {filetype} not recognized. Defaulting to read_generic.",
            stacklevel=2,
        )
    return READERS_DICT.get(filetype, read_generic)  # type: ignore[return-value]


def check_hdul_source(hdulist: fits.HDUList, reader: Reader | None = None) -> str:
    """Returns Kepler and TESS file types given a FITS HDU List.

    This function will detect the file type by looking at both the TELESCOP and
    CREATOR keywords in the first extension of the FITS header. If the file is
    recognized as a Kepler or TESS data product, one of the following strings
    will be returned:

        * `'KeplerTargetPixelFile'`
        * `'TessTargetPixelFile'`
        * `'KeplerLightCurve'`
        * `'TessLightCurve'`
        * `'K2SFF'`
        * `'EVEREST'`
        * `'K2SC'`
        * `'K2VARCAT'`
        * `'QLP'`
        * `'GSFC-ELEANOR-LITE'`
        * `'PATHOS'`
        * `'TASOC'`
        * `'KEPSEISMIC'`
        * `'CDIPS'`
        * `'TGLC'`
        * `'TARS'`
        * `'Folded'`

    If the data product cannot be detected, `None` will be returned.

    Parameters
    ----------
    hdulist : astropy.io.fits.HDUList object
        A FITS file.

    Returns
    -------
    filetype : str or None
        A string describing the detected filetype. If the filetype is not
        recognized, `None` will be returned.
    """

    if reader is None:
        # TODO: Move checks to reader specific files
        # TODO: readers as classes to enforce method signatures?
        # copied over from lightkurve/io/detect/detect_filetype
        # header should be hdulist[0].header == data[0] I think?
        # I think this should now return the reader function

        # Is it an official data product?
        # Use `creator` keyword to determine tpf or lc
        creator = hdulist[0]["creator"].lower()
        origin = hdulist[0]["origin"].lower()
        if "folded" in creator:
            # check if the file was a folded lightcurve,
            # as saved by lightkurve.FoldedLightCurve().to_fits()
            # TODO: Call reader once written
            # return read_folded
            return "Folded"

        if "TELESCOP" in hdulist[0]():
            # use `telescop` keyword to determine mission
            telescop = hdulist[0]["telescop"].lower()
        else:
            # Some old custom TESS data did not define the `TELESCOP` card
            telescop = hdulist[0]["mission"].lower()

        if telescop == "kepler":
            # Kepler TPFs will contain "TargetPixelExporterPipelineModule"
            if "targetpixel" in creator:
                return "KeplerTargetPixelFile"
            # Kepler LCFs will contain "FluxExporter2PipelineModule"
            if "fluxexporter" in creator or "lightcurve" in creator:
                # TODO: Call reader once written
                # return read_keplerlc
                return "KeplerLightCurve"
        elif telescop == "tess":
            if "lightcurve" in creator:
                # TESS LCFs will contain "LightCurveExporterPipelineModule"
                return "TessLightCurve"
            if "targetpixel" in creator or "stsci" in origin:
                # TESS TPFs will contain "TargetPixelExporterPipelineModule"
                # Early versions of TESScut did not set a good CREATOR keyword
                return "TessTargetPixelFile"

        # The 'origin' fits header value gives institution responsible for creating the file
        # Is it a MIT/QLP TESS FFI Quicklook Pipeline light curve?
        # cf. http://archive.stsci.edu/hlsp/qlp
        if "mit/qlp" in origin:
            return "QLP"

        if "diamante" in origin:
            return "Diamante"
        # Is it a TESS All-Sky Rotation Survey (TARS) light curve?
        # cf. https://archive.stsci.edu/hlsp/tars
        if hdulist[0].get("HLSPID", "").strip().upper() == "TARS":
            # TODO: Call reader once written
            # return read_tars
            return "TARS"

        # Is it a vanilla eleanor or GSFC-ELEANOR-LITE light curve?
        if (
            hdulist[0].get("LITE") is not None
            and hdulist[0].get("PCORIGIN") is not None
        ):
            # TODO: Call reader once written
            # return read_eleanor
            return "GSFC-ELEANOR-LITE"

        # Is it a PATHOS TESS light curve?
        # cf. http://archive.stsci.edu/hlsp/pathos
        # The 'pathos' name doesn't stay in the filename if when we use fits.open
        # to download a file, so we have to check for all the important columns
        # This will cause problems if another HLSP has the exact same colnames...
        if all(
            x in hdulist[1].columns.names
            for x in [
                "PSF_FLUX_RAW",
                "PSF_FLUX_COR",
                "AP4_FLUX_RAW",
                "AP4_FLUX_COR",
                "SKY_LOCAL",
            ]
        ):
            # TODO: Call reader once written
            # return read_pathos
            return "PATHOS"

        # Is it a TASOC TESS light curve?
        # cf. https://tasoc.dk and https://archive.stsci.edu/hlsp/tasoc
        if hdulist[0].get("ORIGIN") == "TASOC/Aarhus":
            # TODO: Call reader once written
            # return read_tasoc
            return "TASOC"

        # Is it a CDIPS TESS light curve?
        # cf. http://archive.stsci.edu/hlsp/cdips
        if "cdips" in hdulist[0].get("ORIGIN", "").lower():
            # TODO: Call reader once written
            # return read_cdips
            return "CDIPS"

        # Is it a K2VARCAT file?
        # There are no self-identifying keywords in the header, so go by filename.
        fname = hdulist.filename() if callable(hdulist.filename) else hdulist.filename
        if fname is not None and "hlsp_k2varcat" in fname:
            # TODO: Call reader once written
            # return read_k2varcat
            return "K2VARCAT"

        # Is it a K2SC file?
        if "k2sc" in hdulist[0].get("creator", "").lower():
            # TODO: Call reader once written
            # return read_k2sc
            return "K2SC"

        # Is it a K2SFF file?
        try:
            # There are no metadata keywords identifying K2SFF FITS files,
            # so we go by structure.
            if (
                hdulist[1].header.get("EXTNAME") == "BESTAPER"
                and hdulist[1].header.get("TTYPE4") == "ARCLENGTH"
            ):
                # TODO: Call reader once written
                # return read_k2sff
                return "K2SFF"
        except Exception:  # noqa: S110, BLE001
            pass

        # Is it an EVEREST file?
        try:
            if "EVEREST" in str(hdulist[0].get("COMMENT")):
                # TODO: Call reader once written
                # return read_everest
                return "EVEREST"
        except Exception:  # noqa: S110, BLE001
            pass

        # Is it a KEPSEISMIC file?
        if hdulist[0].get("ORIGIN") == "CEA & SSI":
            # TODO: Call reader once written
            # return read_kepseismic
            return "KEPSEISMIC"

        # Is it a TGLC file?
        if hdulist[0].get("ORIGIN") == "UCSB/TGLC":
            # TODO: Call reader once written
            # return read_tglc
            return "TGLC"

    return "Unknown"
