"""Contains all global validations."""

from src.constants.data_types import Array1D, Array1DList


class ValidateJSONValues:
    """Prevent reading '0' or '1' as as bool."""

    @staticmethod
    def is_integer(val) -> bool:
        return isinstance(val, (int) or isinstance(val, bool))

    @staticmethod
    def is_float(val) -> bool:
        return isinstance(val, (int, float) or isinstance(val, bool))


def is_arrays_resolution_match(
    *arrays: Array1D | Array1DList,
    res: int | None = None,
    raise_err: bool = False,
) -> bool:
    """
    Raise error or return False if resolution does not match.

    Parameters
    ----------
    *arrays:   Any number of arrays to check for matching resolution.
    res:       Correct resolution.
    raise_err: Raise error or not.
    """
    if not res:
        res = len(arrays[0])

    for array in arrays:
        if len(array) != res:
            if raise_err:
                raise ValueError("Array resolution does not match")
            return False
    return True


def is_point(pt) -> bool:
    """A 'Point' is a list contains only two floats."""
    if not isinstance(pt, list) or len(pt) != 2:
        return False
    for val in pt:
        if not ValidateJSONValues.is_float(val):
            return False
    return True


def is_list_of_coordinates_valid(pts) -> bool:
    """Check if the points matches the type for a list of 'Point'."""
    for pt in pts:
        if not isinstance(pt, list) or len(pt) != 2:
            return False
        valid = is_point(pt)
        if not valid:
            return False
    return True
