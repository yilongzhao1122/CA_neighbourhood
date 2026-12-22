"""Draw the individual catalogue components using the source panel identifiers."""

from layout import Canvas, SHEETS, page, save, single, sys
from shared import rare, upset
import panel_a, panel_b, panel_c, panel_d, supplement

# Panel identifiers in this earlier source set differ from the manuscript.
# Plot individual components only, as the combined layouts have since changed.
main = {
    "a": panel_a.draw,
    "b": panel_b.draw,
    "c": panel_c.draw,
    "d": panel_d.draw,
    "S1a": supplement.S1a,
}
if __name__ == "__main__":
    for n in sys.argv[1:] or list(main):
        single(n, main[n])
