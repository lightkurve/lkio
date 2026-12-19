"""SPOC specific reading function"""

from collections.abc import Iterable
from pathlib import Path
from typing import Any

import lkdata
from astropy.io import fits
from astropy.wcs import WCS

from ..generic import get_hdul, read_generic
from ..mission import build_aperture, load_cosmicray_extension


def check_origin(hdulist: fits.HDUList) -> bool:
    # ? Maybe return reader directly?

    # Is it an official data product?
    # Use `creator` keyword to determine tpf or lc
    creator = hdulist[0]["creator"].lower()
    origin = hdulist[0]["origin"].lower()
    # check if the file was a folded lightcurve, as saved by lightkurve.FoldedLightCurve().to_fits()
    if "folded" in creator:
        # ? Is this right?
        return True
    # use `telescop` keyword to determine mission
    if "TELESCOP" in hdulist[0]():
        telescop = hdulist[0]["telescop"].lower()
    else:
        # Some old custom TESS data did not define the `TELESCOP` card
        telescop = hdulist[0]["mission"].lower()
    if telescop == "kepler":
        # Kepler TPFs will contain "TargetPixelExporterPipelineModule"
        if "targetpixel" in creator:
            return False  # use tpf-reader
        # Kepler LCFs will contain "FluxExporter2PipelineModule"
        if "fluxexporter" in creator or "lightcurve" in creator:
            # ? Is this right?
            return True
    elif telescop == "tess":
        # TESS TPFs will contain "TargetPixelExporterPipelineModule"
        if "targetpixel" in creator:
            return False  # use TPF reader
        # TESS LCFs will contain "LightCurveExporterPipelineModule"
        if "lightcurve" in creator or "stsci" in origin:
            return True
    return False


def read_spoc(
    file: str | Path | fits.HDUList,
    flux_key: str | None = None,
    time_keys: Iterable[str] | None = None,
    data_keys: Iterable[str] | None = None,
    error_syntax: str | Iterable[str] | None = "{key}_ERR",
    boolean_keys: Iterable[str] | None = None,
    bitwise_keys: Iterable[str] | None = None,
) -> list[dict[str, Any] | lkdata.DataSet]:
    """Helper function to read in a TESS fits file processed by the SPOC pipeline

    Parameters
    ----------
    file : str, pathlib.Path, astropy.io.fits.HDUList
        The path to the fits file or HDUList
    flux : str, optional
        The parameter to use as the default flux value.
        If unspecified, this will be 'FLUX' for target pixel files and
        'PDCSAP_FLUX' for lightcurves
    time_keys : list, optional
        Time data contained in the fits file. These will be used as the time
        indices for the DataSet. By default ['TIME', 'TIMECORR', 'CADENCENO']
    data_keys : list, optional
        Series or cube data contained by the fits file. By default
        ['FLUX','RAW_CNTS','SAP_FLUX','SAP_BKG','PDCSAP_FLUX','FLUX_BKG',
        'PSF_CENTR1','PSF_CENTR2','MOM_CENTR1','MOM_CENTR2',
        'POS_CORR1','POS_CORR2']
    boolean_keys : list, optional
        boolean series or cube data contained by the fits file, by default []
    bitwise_keys : list, optional
        Bitwise series or cube data, by default ['QUALITY'] for the TESS data
        quality flags which are stored as a bitwise array

    Returns
    -------
    ds
        lkdata.DataSet containing data from the fits file
    """

    hdu = get_hdul(file)

    time_keys = time_keys or ["TIME", "TIMECORR", "CADENCENO"]
    data_keys = data_keys or [
        "FLUX",
        "RAW_CNTS",
        "SAP_FLUX",
        "SAP_BKG",
        "PDCSAP_FLUX",
        "FLUX_BKG",
        "PSF_CENTR1",
        "PSF_CENTR2",
        "MOM_CENTR1",
        "MOM_CENTR2",
        "POS_CORR1",
        "POS_CORR2",
    ]
    boolean_keys = boolean_keys or []
    bitwise_keys = bitwise_keys or ["QUALITY"]

    ds = read_generic(
        file=hdu,
        time_keys=time_keys,
        data_keys=data_keys,
        error_syntax=error_syntax,
        boolean_keys=boolean_keys,
        bitwise_keys=bitwise_keys,
        close_file=False,
    )
    for dataset in ds:
        if isinstance(dataset, lkdata.DataSet):
            dataset.meta["wcs"] = WCS(hdu[1].header)
            if not flux_key:
                flux_key = "PDCSAP_FLUX" if len(dataset.cubes) == 0 else "FLUX"
            if flux_key != "FLUX":
                dataset.data_products["FLUX"] = dataset.data_products[flux_key]
                dataset.meta["units"]["FLUX"] = dataset.meta["units"][flux_key]

            dataset.meta["FLUX_ORIGIN"] = flux_key

            shape = dataset.data_products["FLUX"].array.shape
            dataset.meta["aperture"] = build_aperture(hdu, shape)

            # 20-second TESS data products have a 'COSMIC RAY' extension to show the
            # pipeline-removed cosmic rays. We add the array as a DataCube as necessary.
            cr = load_cosmicray_extension(hdu)
            if cr is not None:
                dataset.meta["cosmic ray"] = True
                dataset.data_products["COSMIC_RAY"] = lkdata.DataCube(
                    data=cr[dataset.meta["timemask"]]
                )
            else:
                dataset.meta["cosmic ray"] = False

    hdu.close()
    return ds
