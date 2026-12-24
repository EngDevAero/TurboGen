"""Contains colour themes for light/dark mode."""

from typing import TypedDict


class Theme(TypedDict):
    bg_primary: str
    bg_surface: str
    bg_muted: str

    fg_primary: str
    fg_secondary: str
    fg_muted: str

    accent: str
    accent_muted: str

    border: str
    divider: str

    highlight: str
    gridline: str
    axis: str

    valid: str
    invalid: str


Light_THEME: Theme = {
    "bg_primary": "white",
    "bg_surface": "whitesmoke",
    "bg_muted": "silver",
    "fg_primary": "blue",
    "fg_secondary": "darkblue",
    "fg_muted": "steelblue",
    "accent": "peru",
    "accent_muted": "saddlebrown",
    "border": "black",
    "divider": "black",
    "highlight": "crimson",
    "gridline": "grey",
    "axis": "black",
    "valid": "green",
    "invalid": "red",
}

DARK_THEME: Theme = {
    "bg_primary": "black",
    "bg_surface": "midnightblue",
    "bg_muted": "darkblue",
    "fg_primary": "cyan",
    "fg_secondary": "darkcyan",
    "fg_muted": "dodgerblue",
    "accent": "salmon",
    "accent_muted": "darksalmon",
    "border": "darkcyan",
    "divider": "darkblue",
    "highlight": "gold",
    "gridline": "darkblue",
    "axis": "steelblue",
    "valid": "lightgreen",
    "invalid": "lightred",
}
