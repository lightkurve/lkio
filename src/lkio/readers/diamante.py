# Reader for diamante light curves
from collections.abc import Iterable
from pathlib import Path
from typing import Any

import lkdata
from astropy.io import fits

from ..generic import get_hdul, read_generic


def read_diamante(
    file: str | Path | fits.HDUList,
    flux: str = "LC1_AP3",
    time_keys: Iterable[str] | None = None,
    data_keys: Iterable[str] | None = None,
    # error_keys = ['ELC0_AP1']
    # alternatively, could get all data by using keys = hdu[1].header['TTYPE*']. This includes time columns though
    boolean_keys: Iterable[str] | None = None,
    bitwise_keys: Iterable[str] | None = None,
) -> list[dict[str, Any] | lkdata.DataSet]:
    """Helper function to read in a TESS fits file processed by the SPOC pipeline

    Parameters
    ----------
    file : str, astropy.io.fits.HDUList
        if string, the path to the fits file. Alternatively can pass an HDUList
    flux : _type_, optional
        the parameter to use as the default flux value. If unspecified, this will be 'FLUX' for target pixel files and 'PDCSAP_FLUX' for lightcurves
    time_keys : list, optional
        time data contained in the fits file. These will be used as the time indices for the DataSet. By default ['TIME', 'TIMECORR', 'CADENCENO']
    data_keys : list, optional
        series or cube data contained by the fits file, by default ['FLUX','RAW_CNTS','SAP_FLUX','SAP_BKG','PDCSAP_FLUX','FLUX_BKG','PSF_CENTR1','PSF_CENTR2','MOM_CENTR1','MOM_CENTR2', 'POS_CORR1','POS_CORR2']
    boolean_keys : list, optional
        boolean series or cube data contained by the fits file, by default []
    bitwise_keys : list, optional
        Bitwise series or cube data, by default ['QUALITY'] for the TESS data quality flags which are stores as a bitwise array

    Returns
    -------
    ds
        lkdata.DataSet containing data from the fits file
    """
    if time_keys is None:
        time_keys = ["BTJD"]

    if data_keys is None:
        data_keys = [
            "LC0_AP1",
            "LC1_AP1",
            "LC2_AP1",
            "LC0_AP2",
            "LC1_AP2",
            "LC2_AP2",
            "LC0_AP3",
            "LC1_AP3",
            "LC2_AP3",
            "LC0_AP4",
            "LC1_AP4",
            "LC2_AP4",
            "SKY",
            "RA_AP1",
            "DEC_AP1",
            "RA_AP2",
            "DEC_AP2",
            "RA_AP3",
            "DEC_AP3",
            "RA_AP4",
            "DEC_AP4",
        ]
    if boolean_keys is None:
        boolean_keys = []
    if bitwise_keys is None:
        bitwise_keys = ["FLAG_AP1", "FLAG_AP2", "FLAG_AP3", "FLAG_AP4"]

    hdu = get_hdul(file)

    # Diamante does not contain the required 'EXTNAME' keyword, so add it here
    hdu[0].header["EXTNAME"] = "PRIMARY"
    hdu[1].header["EXTNAME"] = "LIGHTCURVE"
    # Diamante errors are E{key} rather than {key}_ERR.

    ds = read_generic(
        file=hdu,
        time_keys=time_keys,
        data_keys=data_keys,
        boolean_keys=boolean_keys,
        bitwise_keys=bitwise_keys,
        error_syntax="E{key}",
        close_file=True,
    )
    for dataset in ds:
        if isinstance(dataset, lkdata.DataSet):
            if flux != "FLUX":
                dataset.data_products["FLUX"] = dataset.data_products[flux]
                if flux.split("_", maxsplit=1)[0] == "LCO":
                    dataset.meta["units"]["FLUX"] = "e-/s"
                else:
                    dataset.meta["units"]["FLUX"] = None

            dataset.meta["FLUX_ORIGIN"] = flux

            # No WCS as the header does not include the required keywords

            # diamente lc does not contain the aperture in the same way as SPOC
            # it only had the aperture radius. You can get this from the default flux column
            ap = flux.split("AP")[1]
            dataset.meta["aperture"] = ap

    return ds
