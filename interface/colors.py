"""One color per dye, shared by every plot. None means the text color."""

DYES: dict[str, str | None] = {
    "6-FAM": "#2f62d9",
    "VIC": "#23805a",
    "NED": None,
    "PET": "#d63636",
    "LIZ": "#d98a1f",
}
MARKER_DYES = [dye for dye in DYES if dye != "LIZ"]  # LIZ is the size standard
TO_CHECK = "#d97706"
