from collections.abc import Callable
from typing import Any
from zipfile import Path

from astropy.io import fits
from lkdata import DataSet

from .readers import check_hdul_source, get_reader


def _read(
    file: str | Path | fits.HDUList, reader: str | Callable[..., Any] | None = None
) -> list[dict[str, Any] | DataSet]:
    """Turn the file/hdu into a generic lkdata DataSet
    Args
    ------
        file : str | Path | HDUList

        reader : str | Callable, optional
            Reader to use.  If None, tries to find correct reader.
    Returns
    -------
    DataSet
    """

    # TODO: add support for asdf
    # this is jank.  sort for caps, compressed, anything else?
    # if file.split(".")[-1] == "fits":
    #     [do stuff below]
    # if file.split(".")[-1] == "asdf":
    #     reader = read_generic_asdf
    if isinstance(file, (str, Path)):
        hdul = fits.open(str)
    elif isinstance(file, fits.HDUList):
        hdul = file
    filetype = check_hdul_source(hdul, reader=reader)  # type: ignore[arg-type]
    reader = get_reader(filetype)
    return reader(hdul)


def read(files: list[str | fits.HDUList]) -> list[list[dict[str, Any] | DataSet]]:
    return [_read(file) for file in files]
