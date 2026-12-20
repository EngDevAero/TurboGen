from matplotlib.figure import Figure
from matplotlib.axes import Axes
from mpl_toolkits.mplot3d.axes3d import Axes3D
import matplotlib.lines as mlines

from .data_types import Array1D, FloatOrArray


# 2D plots
Plot2D = list[mlines.Line2D]  # 2D plot
Plot2DList = list[Plot2D]  # List of 2D plots
Figure2D = Figure
AxesFigure2D = Axes
FigComponents2D = tuple[Figure2D, AxesFigure2D]

# 3D plots
Figure3D = Figure
AxesFigure3D = Axes3D
FigComponents3D = tuple[Figure3D, AxesFigure3D]
