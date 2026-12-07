"""The house style the notebooks' figures share.

Moved verbatim from the notebooks' helper cells on 2026-12-07."""



def house_style(ax, gridline="#B7C6CF"):
    """Value gridlines only, no top/right/left spines."""
    ax.grid(axis="y", linewidth=0.5, color=gridline)
    ax.grid(axis="x", visible=False)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", which="both", length=0)


def headline(fig, title, subtitle, left=0.11, top=0.93):
    """Title (the finding) and subtitle (what is measured), left-aligned above the axes."""
    fig.text(left, top, title, fontsize=13, fontweight="bold", ha="left")
    fig.text(left, top - 0.055, subtitle, fontsize=9.5, color="0.3", ha="left")
