from typing import TypeVar
import numpy.typing as npt
import numpy as np

# Coordinate points
Point = tuple[float, float]
Points = list[Point]

# 1D
Array1D = npt.NDArray[np.float64]
Array1DList = list[Array1D]

# 2D
Array2D = npt.NDArray[np.float64]
Array2DList = list[Array2D]

# 3D
Array3D = npt.NDArray[np.float64]

FloatOrArray = float | npt.NDArray[np.float64]
FloatArrayPair = TypeVar("FloatArrayPair", float, Array1D, Array1DList, Array2D)
Coords2D = tuple[Array1D, Array1D]  # 2D coordinates
Coords3D = tuple[FloatOrArray, FloatOrArray, FloatOrArray]
