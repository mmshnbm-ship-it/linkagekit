"""linkagekit -- kinematic analysis of planar four-bar linkages."""

from .fourbar import AssemblyError, FourBar, LinkageState

__version__ = "0.1.0"
__all__ = ["FourBar", "LinkageState", "AssemblyError", "__version__"]
