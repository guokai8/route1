"""
c3_data.py —— C3（第二版）的数据与模型层：K562 essential 的观测量、严格分裂下的模型拟合与预测、测量前特征与先验。

与第一版（5 折交叉拟合预测）的区别：每次划分都在训练池 P 上**重新训练**模型，校准集 B 与测试集 T 从不参与训练，
所以 B、T 的误差由同一个模型给出（严格分裂保形）；留出家族时模型也没见过该家族（真正的模型侧新颖）。
P 内部用 5 折交叉拟合得到"样本外"误差，只用于拟合尺度模型 / ρ̃ / 权重模型（不影响有效性）。

测量前特征
  design    log 细胞数、靶基因基线表达、log(1 + GO 注释数)
  go_rho    GO 近邻（Jaccard 前 20，按相似度加权）在 P 中的实测信度均值
  go_eff    同上，log 观测效应范数的均值
  emb_rho   线性模型基因嵌入空间中前 20 个近邻（P 中）的实测信度均值
  x_rho_<来源> / x_eff_<来源> / x_cells_<来源>  跨细胞系先验：同一基因在其他筛选（独立实验）中的
            实测信度、log 效应范数、log 细胞数；该筛选没测的基因为 NaN（梯度提升树原生处理缺失）
  x_err_<来源>  同一基因在该筛选上线性模型的交叉拟合误差 1 − r（"这个基因在别的细胞系里好不好预测"）
数据集与跨细胞系来源见 DATASETS / XLINE_SOURCES：4 个 Weissman 实验室筛选各用其余三个作先验；
  X-Atlas（Xaira，另一实验室、另一平台）的两个细胞系默认用 4 个 Weissman 筛选（跨实验室迁移）。
  数据集名可写成 "目标:来源1+来源2" 来指定先验来源，例如 "k562:hct116+hek293t"（反方向迁移）
半深度测量（模拟"新筛选只测了一半细胞"）：观测 delta = 第 0 半（H0）；细胞数 = 第 0 半的细胞数；
  该测量的信度 = r(H0, H1)（两半之间的相关，不做 Spearman-Brown，因为测量本身只有半数细胞）
模型侧特征：nn（−NN 余弦距离）、norm（预测范数，相对训练平均 delta）、emb（−嵌入新颖度）
"""
import pathlib
import pickle
import sys
from dataclasses import dataclass

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import k562_phase3_minimal as p3  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]
K_NN = 20
# 按 guide 聚合的筛选（extract_k562_replogle.py 的输出）
AGG = ROOT / "data" / "scperturb_agg"
DATASETS = {"k562": ROOT / "data" / "replogle2022" / "k562ess" / "k562ess_agg.npz",
            "rpe1": AGG / "rpe1_replogle_agg.npz", "hepg2": AGG / "hepg2_nadig_agg.npz", "jurkat": AGG / "jurkat_nadig_agg.npz",
            # X-Atlas/Orion（agg_xatlas.py v2，含批次信息 → 批次匹配的 delta）
            "hct116": ROOT / "data" / "xatlas_agg_v2" / "xatlas_hct116_agg.npz",
            "hek293t": ROOT / "data" / "xatlas_agg_v2" / "xatlas_hek293t_agg.npz",
            # 审稿修改（R2-M3）：X-Atlas 全基因组靶点集合（agg_xatlas.py --targets ALL）
            "hct116_gw": ROOT / "data" / "xatlas_agg_gw" / "xatlas_hct116_agg.npz",
            "hek293t_gw": ROOT / "data" / "xatlas_agg_gw" / "xatlas_hek293t_agg.npz",
            # 伪前瞻检验（plan/prospective_protocol.md）：Replogle 2022 K562 全基因组筛选，冻结预测前未打开
            "k562_gwps": ROOT / "data" / "replogle2022" / "k562gwps" / "k562gwps_agg.npz"}
# 各筛选上线性模型的 5 折交叉拟合结果（k562_phase3_minimal.py 的输出），用作跨细胞系"误差先验"
PHASE3 = {"k562": ROOT / "results" / "k562_phase3", "rpe1": ROOT / "results" / "phase3_rpe1",
          "hepg2": ROOT / "results" / "phase3_hepg2", "jurkat": ROOT / "results" / "phase3_jurkat",
          "hct116": ROOT / "results" / "phase3_xatlas_hct116", "hek293t": ROOT / "results" / "phase3_xatlas_hek293t",
          "hct116_gw": ROOT / "results" / "phase3_xatlas_hct116_gw", "hek293t_gw": ROOT / "results" / "phase3_xatlas_hek293t_gw",
          "k562_gwps": ROOT / "results" / "phase3_k562_gwps"}
WEISSMAN = ("k562", "rpe1", "hepg2", "jurkat")
XATLAS = ("hct116", "hek293t", "hct116_gw", "hek293t_gw")
# 默认先验来源：Weissman 筛选用其余三个 Weissman 筛选；X-Atlas 用 4 个 Weissman 筛选
XLINE_SOURCES = {**{k: [o for o in WEISSMAN if o != k] for k in WEISSMAN}, **{k: list(WEISSMAN) for k in XATLAS},
                 # 伪前瞻：全部已有筛选（X-Atlas 用全基因组版本，覆盖非必需基因）
                 "k562_gwps": [*WEISSMAN, "hct116_gw", "hek293t_gw"]}


def parse(dataset: str) -> tuple[str, list]:
    """"目标" 或 "目标:来源1+来源2" → (目标, 先验来源列表)。目标可带后缀 "@ntc0"（X-Atlas 不做 NTC 回归）或 "@rhoraw"（只把实测信度换成未校正版本），C1 对照用。"""
    target, _, src = dataset.partition(":")
    base = target.split("@")[0]
    return target, (src.split("+") if src else XLINE_SOURCES[base])


@dataclass(frozen=True)
class Data:
    name: str               # 数据集名称
    xcols: tuple            # 跨细胞系先验列名
    df: pd.DataFrame        # 每个靶基因一行：target, n_cells, gene_idx, basal, rho, delta_norm, log_cells, go_n
    D: np.ndarray           # 观测 delta（靶基因 × 基因）
    H0: np.ndarray          # 第 0 半细胞的 delta（半深度测量）
    H1: np.ndarray          # 第 1 半细胞的 delta（独立的另一半；审稿意见 R1-M2 的独立评估）
    mask: np.ndarray        # False = 靶基因本身（评估时去掉）
    baseline: np.ndarray    # 对照平均表达
    J: np.ndarray           # GO Jaccard 相似度（对角线为 0）
    go: tuple               # 每个靶基因的 GO 项集合


def load(dataset: str = "k562") -> Data:
    target, sources = parse(dataset)
    base, _, opt = target.partition("@")
    ntc_pcs = 1 if base in XATLAS and opt != "ntc0" else 0
    df, D, H0, H1, genes, baseline = p3.load(DATASETS[base], ntc_pcs=ntc_pcs)
    keep = df.gene_idx.to_numpy() >= 0
    df, D, H0, H1 = df[keep].reset_index(drop=True), D[keep], H0[keep], H1[keep]
    n = len(df)
    mask = np.ones(D.shape, bool)
    mask[np.arange(n), df.gene_idx.to_numpy()] = False
    df["rho_half"] = p3.rowcorr(H0, H1, mask)
    df["rho"] = p3.sb(df.rho_half.to_numpy())
    if opt == "rhoraw":  # C1 对照：误差与 delta 用 NTC 回归后的版本，只把实测信度换成未校正（被抬高）的版本
        dfr, _, H0r, H1r, _, _ = p3.load(DATASETS[base], ntc_pcs=0)
        kr = dfr.gene_idx.to_numpy() >= 0
        dfr, H0r, H1r = dfr[kr].reset_index(drop=True), H0r[kr], H1r[kr]
        assert list(dfr.target) == list(df.target)
        df["rho_half"] = p3.rowcorr(H0r, H1r, mask)
        df["rho"] = p3.sb(df.rho_half.to_numpy())
    df["log_cells_half"] = np.log(np.maximum(df.n_cells0, 1))
    ok = np.isfinite(df.rho.to_numpy())  # 某一半没有细胞时信度无定义（RPE1 4 个、HepG2 2 个、Jurkat 9 个；K562 无）
    df, D, H0, H1, mask = df[ok].reset_index(drop=True), D[ok], H0[ok], H1[ok], mask[ok]
    n = len(df)
    df["delta_norm"] = np.linalg.norm(np.where(mask, D, 0), axis=1)
    df["log_eff"] = np.log(df.delta_norm)
    df["log_cells"] = np.log(df.n_cells)
    xf = xline_features(df.target.tolist(), sources)
    xcols = list(xf.columns)
    df = pd.concat([df, xf], axis=1)
    go = go_sets(df.target)
    df["go_n"] = np.log1p([len(g) for g in go])
    J = go_jaccard(go)
    return Data(name=dataset, xcols=tuple(xcols), df=df, D=D, H0=H0, H1=H1, mask=mask, baseline=baseline, J=J, go=go)


def go_sets(targets) -> tuple:
    g2go = pickle.load(open(ROOT / "data" / "gears_local" / "gene2go_all.pkl", "rb"))
    return tuple(frozenset(g2go.get(t, ())) for t in targets)


def go_jaccard(go: tuple) -> np.ndarray:
    """GO 注释集合两两之间的 Jaccard 相似度（对角线为 0）。"""
    terms = sorted(set().union(*go))
    ti = {t: i for i, t in enumerate(terms)}
    rows = [i for i, g in enumerate(go) for _ in g]
    cols = [ti[t] for g in go for t in sorted(g)]
    M = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(go), len(terms)))
    inter = (M @ M.T).toarray()
    size = np.asarray(M.sum(1)).ravel()
    J = inter / np.maximum(size[:, None] + size[None, :] - inter, 1)
    np.fill_diagonal(J, 0)
    return J


def xline_features(targets, sources: list) -> pd.DataFrame:
    """跨细胞系先验：来源筛选中同一基因的实测信度、效应、细胞数与线性模型误差。"""
    out = pd.DataFrame(index=range(len(targets)))
    for src in sources:
        x = agg_summary(DATASETS[src])
        for c in ["rho", "eff", "cells"]:
            out[f"x_{c}_{src}"] = [x[c].get(t, np.nan) for t in targets]
        r_src = pd.read_csv(PHASE3[src] / "per_target.csv").set_index("target").r_linear
        out[f"x_err_{src}"] = 1 - r_src.reindex(list(targets)).to_numpy()
    return out


XLINE_CACHE = ROOT / "results" / "xline_cache"  # agg_summary 的缓存（每个来源一个 CSV），无原始聚合文件时（如 Colab）使用


def agg_summary(path: pathlib.Path) -> dict:
    """从聚合文件算每个靶基因的实测信度、log 效应范数、log 细胞数（与 load 中的定义一致）。
    聚合文件不存在而缓存 results/xline_cache/<名>.csv 存在时读缓存（由 build_xline_cache 生成，数值相同）。"""
    _match = {v: k for k, v in DATASETS.items()}
    name = _match.get(path, "")
    cache = XLINE_CACHE / f"{name}.csv"
    if not path.exists() and cache.exists():
        c = pd.read_csv(cache)
        return {k: dict(zip(c.target, c[k])) for k in ("rho", "eff", "cells")}
    df, D, H0, H1, genes, _ = p3.load(path, ntc_pcs=1 if name in XATLAS else 0)
    mask = np.ones(D.shape, bool)
    ok = df.gene_idx.to_numpy() >= 0
    mask[np.where(ok)[0], df.gene_idx.to_numpy()[ok]] = False
    rho = p3.sb(p3.rowcorr(H0, H1, mask))
    eff = np.log(np.linalg.norm(np.where(mask, D, 0), axis=1))
    t = df.target.to_numpy()
    return dict(rho=dict(zip(t, rho)), eff=dict(zip(t, eff)), cells=dict(zip(t, np.log(df.n_cells))))


def knn_mean(sim: np.ndarray, vals: np.ndarray, k: int = K_NN) -> np.ndarray:
    """每行取相似度最高的 k 个（列 = 参考集），按相似度加权平均参考值。sim 中自身应已置为 −inf / 0。"""
    idx = np.argpartition(-sim, k - 1, axis=1)[:, :k]
    w = np.clip(np.take_along_axis(sim, idx, 1), 0, None) + 1e-9
    return (w * vals[idx]).sum(1) / w.sum(1)


def _mse(pred, obs, mask, mu):
    return np.array([np.mean((p[m] - o[m]) ** 2) for p, o, m in zip(pred, obs, mask)])


# 误差定义（越大越差）：e(pred, obs, mask, 训练平均 delta)
ERRORS = {"r": lambda p, o, m, mu: 1 - p3.rowcorr(p, o, m),
          "rc": lambda p, o, m, mu: 1 - p3.rowcorr(p - mu, o - mu, m),
          "mse": _mse}


def fit_predict(d: Data, train: np.ndarray, query: np.ndarray, model: str, half: np.ndarray | None = None,
                metric: str = "r") -> dict:
    """在 train 上训练，对 query 预测；返回误差 e 与模型侧特征，以及（线性模型的）基因嵌入 G。
    half：布尔数组（与 query 对齐），True 的扰动用半深度测量 H0 计算误差。
    metric：误差定义。r → 1 − r；rc → 1 − r_c（预测与观测都减去训练平均 delta，只看扰动特异部分）；
      mse → 读出基因上的均方误差（靶基因除外）。"""
    gi = d.df.gene_idx.to_numpy()
    mu = d.D[train].mean(0)
    G = None
    if model == "linear":
        G, W, b = p3.fit_linear(d.D[train], gi[train], d.baseline)
        pred = (G @ W @ G[gi[query]].T).T + b
        emb = -np.min(np.linalg.norm(G[gi[query]][:, None, :] - G[gi[train]][None, :, :], axis=2), axis=1)
    else:
        pred = np.tile(mu, (len(query), 1))
        emb = np.zeros(len(query))
    obs = d.D[query] if half is None else np.where(half[:, None], d.H0[query], d.D[query])
    err = ERRORS[metric]
    e = err(pred, obs, d.mask[query], mu)
    e_half = err(pred, d.H0[query], d.mask[query], mu)  # 同一预测对半深度测量的误差（深度匹配校准用）
    Dn = d.D[train] / np.linalg.norm(d.D[train], axis=1, keepdims=True)
    pn = pred / np.linalg.norm(pred, axis=1, keepdims=True)
    nn = -(1 - (pn @ Dn.T).max(1))
    norm = np.linalg.norm(np.where(d.mask[query], pred - mu, 0), axis=1)
    return dict(e=e, e_half=e_half, nn=nn, norm=norm, emb=emb, G=G)


def model_features(d: Data, P: np.ndarray, others: np.ndarray, model: str, seed: int,
                   half: np.ndarray | None = None, metric: str = "r") -> pd.DataFrame:
    """P：5 折交叉拟合的样本外误差与特征；others（B ∪ T）：用全部 P 训练的模型。
    同时计算测量前先验（近邻只在 P 中找，P 自身排除自己）。返回按全体下标索引的表（只填 P ∪ others）。"""
    n = len(d.df)
    out = pd.DataFrame(index=np.arange(n), columns=["e", "e_half", "nn", "norm", "emb", "go_rho", "go_eff", "emb_rho"],
                       dtype=float)
    cols = ["e", "e_half", "nn", "norm", "emb"]
    full = fit_predict(d, P, others, model, half, metric)
    out.loc[others, cols] = np.c_[[full[c] for c in cols]].T
    fold = np.random.default_rng(seed).permutation(len(P)) % 5
    for f in range(5):
        tr, te = P[fold != f], P[fold == f]
        r = fit_predict(d, tr, te, model, metric=metric)
        out.loc[te, cols] = np.c_[[r[c] for c in cols]].T
    rho, eff = d.df.rho.to_numpy(), d.df.log_eff.to_numpy()
    q = np.r_[P, others]
    S = d.J[np.ix_(q, P)].copy()
    S[np.arange(len(P)), np.arange(len(P))] = -np.inf  # P 自身排除自己
    out.loc[q, "go_rho"] = knn_mean(S, rho[P])
    out.loc[q, "go_eff"] = knn_mean(S, eff[P])
    # 嵌入近邻：用 P 上训练的线性模型的基因嵌入（均值模型没有嵌入，也用线性模型的嵌入作为基因特征）
    G = full["G"] if full["G"] is not None else p3.fit_linear(d.D[P], d.df.gene_idx.to_numpy()[P], d.baseline)[0]
    E = G[d.df.gene_idx.to_numpy()]
    E = E / np.linalg.norm(E, axis=1, keepdims=True)
    Se = E[q] @ E[P].T
    Se[np.arange(len(P)), np.arange(len(P))] = -np.inf
    out.loc[q, "emb_rho"] = knn_mean(Se, rho[P])
    return out


def build_xline_cache(names=WEISSMAN):
    """把来源筛选的 agg_summary 写成小 CSV（供没有原始聚合文件的环境使用）。"""
    XLINE_CACHE.mkdir(parents=True, exist_ok=True)
    for n in names:
        x = agg_summary(DATASETS[n])
        pd.DataFrame({"target": list(x["rho"]), **{k: list(x[k].values()) for k in ("rho", "eff", "cells")}}).to_csv(
            XLINE_CACHE / f"{n}.csv", index=False)
