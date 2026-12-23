"""
style.py —— 论文图的共用样式（Nature 风格：Arial 5–7 pt、双栏 183 mm、可编辑文字的 SVG / PDF）
"""
import matplotlib as mpl
import matplotlib.pyplot as plt

MM = 1 / 25.4
DOUBLE, SINGLE = 183 * MM, 89 * MM
C = {
    "base": "#A8A8A8",      # 基线（普通保形、只用模型侧）
    "base_dark": "#606060",
    "prior": "#7884B4",     # 近邻先验
    "ours": "#0F4D92",      # 跨细胞系先验（本文方法）
    "robust": "#42949E",    # Γ-稳健
    "oracle": "#9A4D8E",    # 回顾参照
    "bad": "#B64342",       # 方向相反 / 失败
    "good": "#2E9E44",
}
LINES = ["k562", "rpe1", "hepg2", "jurkat"]
NAME = {"k562": "K562", "rpe1": "RPE1", "hepg2": "HepG2", "jurkat": "Jurkat"}


def apply():
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
        "svg.fonttype": "none", "pdf.fonttype": 42,
        "font.size": 6, "axes.titlesize": 6.5, "axes.labelsize": 6, "xtick.labelsize": 5.5, "ytick.labelsize": 5.5,
        "legend.fontsize": 5.5, "axes.spines.right": False, "axes.spines.top": False, "axes.linewidth": 0.6,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2, "ytick.major.size": 2,
        "legend.frameon": False, "lines.linewidth": 1.0, "savefig.dpi": 600,
    })


def label(ax, s, x=-0.18, y=1.06):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom", ha="left")


def save(fig, path):
    """不用 bbox_inches="tight"：保证导出宽度严格等于设定的版面宽度（双栏 183 mm）。边距由各图的 subplots_adjust 控制。"""
    fig.savefig(f"{path}.svg")
    fig.savefig(f"{path}.pdf")
    fig.savefig(f"{path}.png", dpi=600)
    plt.close(fig)
