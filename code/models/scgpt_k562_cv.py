"""
scgpt_k562_cv.py —— 基础模型（scGPT whole-human 预训练）在 K562 essential 上做扰动预测微调，5 折交叉拟合，
与 GEARS 用完全相同的数据（GEARS 预处理、下采样后的 k562ess_sub）和相同的 folds.json，输出格式与 gears_k562_cv.py 相同，
可直接接 gears_c2.py / c3_gears.py 的分析。

做法（按 scGPT 官方扰动教程 Tutorial_Perturbation 的设定：只加载 encoder / value_encoder / transformer_encoder，
lr 1e-4，batch 64，StepLR γ = 0.9，按验证损失选最佳 epoch，MSE 损失）：
  输入  一个对照细胞的表达（5000 个基因，log 归一化）+ 每个基因的扰动标记（0 = 未扰动，1 = 被扰动）
  目标  同一扰动下随机一个细胞的表达（细胞层面配对，与 GEARS / scGPT 相同）
  预测  每个测试扰动配 POOL 个对照细胞，平均输出 = 预测的平均表达；5000 个读出基因随机分成 4 块（每块 ≤ MAX_SEQ，
        与训练时的序列长度一致，计算量约为一次输入全部基因的 1/2），被扰动基因在读出基因中时每块都带上
  不确定性  MC dropout：T 次带 dropout 的预测（每个扰动用同一组 MC_POOL 个对照细胞，方差只来自 dropout），
        unc = exp(−mean_g log var_g)（与 GEARS 一样"越大越可信"）
设备：cuda > mps > cpu（SCGPT_DEVICE 可覆盖）。MPS 上注意力权重的 dropout 设为 0（MPS 的 SDPA 不支持 dropout；
  前馈层与残差 dropout 0.2 保留），并关闭嵌套张量快速路径（MPS 未实现，不影响结果）。
两处偏离教程（写入 Methods）：
  1. 1,092 个靶基因中只有 412 个在 5000 个读出基因里；教程只能在输入基因上标记扰动，其余扰动等于没有输入。
     这里给每个样本多加一个 token：被扰动基因的词表编号，值 0，标记 1（scGPT 没有位置编码，输入是基因集合，多一个 token 是自然扩展）；
     被扰动基因在读出基因中时，直接在原位置标记，额外 token 为填充（mask 掉）。
  2. 训练时每个批次随机取 MAX_SEQ 个读出基因（教程同样做法），但强制保留本批次被扰动基因的位置。
权重：whole-human 检查点由 flash-attn 训练，键名 Wqkv → PyTorch 原生 in_proj（q / k / v 排列相同）。
模型代码直接取自 scgpt 0.2.4 wheel 的 model/ 目录（绕开 torchtext / scib 等与本任务无关的依赖），见 import_scgpt()。
用法
  python scgpt_k562_cv.py train --fold f --seed s --epochs E --data <k562ess_sub 目录> --folds <folds.json>
         --ckpt <whole_human 目录> --wheel <解压后的 scgpt wheel 目录> --out <输出目录>
         [--micro m] [--patience k] [--pool n] [--mc-pool n] [--smoke] [--bench n]
  每个 epoch 结束写 <out>/_resume_fold{f}_seed{s}.pt，中断后用同一命令重跑即从断点继续
输出：<out>/fold{f}_seed{s}.npz（conds, pred[n_test, 5000], unc, fold, seed, epochs, n_train, n_val, seconds, best_epoch, val_loss）
"""
import argparse
import json
import logging
import math
import os
import pathlib
import shutil
import sys
import time

import numpy as np
import torch

logger = logging.getLogger(__name__)
BATCH, LR, GAMMA, MAX_SEQ, POOL, MC_T, MC_POOL = 64, 1e-4, 0.9, 1536, 300, 8, 50
EMB, NHEAD, DHID, NLAYERS, DROPOUT = 512, 8, 512, 12, 0.2
PAD, PERT_PAD = "<pad>", 2
LOAD_PREFIX = ("encoder", "value_encoder", "transformer_encoder")


def import_scgpt(wheel_dir: pathlib.Path, dst: pathlib.Path):
    """把 wheel 中 scgpt/model 的 4 个文件复制成独立包 scgpt_min，替换两处包内导入。"""
    pkg = dst / "scgpt_min"
    pkg.mkdir(parents=True, exist_ok=True)
    for f in ["model.py", "generation_model.py", "dsbn.py", "grad_reverse.py"]:
        shutil.copy(wheel_dir / "scgpt" / "model" / f, pkg / f)
    g = (pkg / "generation_model.py").read_text()
    g = g.replace("from ..utils import map_raw_id_to_vocab_id\n", "").replace(
        "from .. import logger\n", "import logging\nlogger = logging.getLogger('scGPT')\n")
    (pkg / "generation_model.py").write_text(g)
    (pkg / "__init__.py").write_text("from .generation_model import TransformerGenerator\n")
    sys.path.insert(0, str(dst))
    from scgpt_min import TransformerGenerator
    return TransformerGenerator


def load_data(data_dir: pathlib.Path, vocab: dict):
    import anndata
    import scipy.sparse as sp
    ad = anndata.read_h5ad(data_dir / "perturb_processed.h5ad")
    X = ad.X.toarray() if sp.issparse(ad.X) else np.asarray(ad.X)
    cond = ad.obs["condition"].astype(str).to_numpy()
    genes = ad.var["gene_name"].astype(str).to_numpy()
    pad_id = vocab[PAD]
    gene_ids = np.array([vocab.get(g, pad_id) for g in genes], np.int64)
    logger.info("数据 %s，%d 个基因中 %d 个在词表中", X.shape, len(genes), int((gene_ids != pad_id).sum()))
    return X.astype(np.float32), cond, genes, gene_ids


def pert_info(c, gidx, vocab):
    """条件 → (读出基因中的位置或 −1, 额外 token 的词表编号或 −1)。"""
    g = c.replace("+ctrl", "").replace("ctrl+", "")
    if g in gidx:
        return gidx[g], -1
    return -1, vocab.get(g, -1)


def make_batch(xc, pos, extra, cols, gene_ids, pad_id, dev):
    """xc: 对照细胞表达 [B, G]；pos / extra: 每个样本的扰动位置 / 额外 token；cols: 本批次用的读出基因位置。"""
    B = len(xc)
    ids = torch.as_tensor(gene_ids[cols], device=dev).repeat(B, 1)
    vals = torch.as_tensor(xc[:, cols], device=dev)
    flags = torch.zeros(B, len(cols), dtype=torch.long, device=dev)
    where = {c: i for i, c in enumerate(cols)}
    for b, p in enumerate(pos):
        if p >= 0:
            flags[b, where[p]] = 1
    ex_id = torch.tensor([e if e >= 0 else pad_id for e in extra], device=dev)[:, None]
    ex_flag = torch.tensor([1 if e >= 0 else PERT_PAD for e in extra], device=dev)[:, None]
    ex_mask = torch.tensor([e < 0 for e in extra], device=dev)[:, None]
    ids = torch.cat([ids, ex_id], 1)
    vals = torch.cat([vals, torch.zeros(B, 1, device=dev)], 1)
    flags = torch.cat([flags, ex_flag], 1)
    mask = torch.cat([torch.zeros(B, len(cols), dtype=torch.bool, device=dev), ex_mask], 1)
    return ids, vals, flags, mask


def build_model(TG, ckpt: pathlib.Path, vocab: dict, dev):
    model = TG(len(vocab), EMB, NHEAD, DHID, NLAYERS, nlayers_cls=3, n_cls=1, vocab=vocab, dropout=DROPOUT,
               pad_token=PAD, pad_value=0, pert_pad_id=PERT_PAD, use_fast_transformer=False)
    sd = torch.load(ckpt / "best_model.pt", map_location="cpu")
    sd = {k.replace("self_attn.Wqkv.", "self_attn.in_proj_"): v for k, v in sd.items()}
    own = model.state_dict()
    use = {k: v for k, v in sd.items() if k.startswith(LOAD_PREFIX) and k in own and own[k].shape == v.shape}
    miss = [k for k in own if k.startswith(LOAD_PREFIX) and k not in use]
    assert not miss, f"预训练权重缺失：{miss[:5]}"
    own.update(use)
    model.load_state_dict(own)
    logger.info("加载预训练参数 %d 个张量（%s）", len(use), "/".join(LOAD_PREFIX))
    return model.to(dev)


class ManualMHA(torch.nn.Module):
    """与 nn.MultiheadAttention 等价的自注意力（共享原模块参数），注意力权重上的 dropout 用 F.dropout 实现，可在 MPS 上运行。"""

    def __init__(self, mha):
        super().__init__()
        self.embed_dim, self.num_heads, self.batch_first = mha.embed_dim, mha.num_heads, mha.batch_first
        self._qkv_same_embed_dim = True
        self.in_proj_weight, self.in_proj_bias, self.out_proj = mha.in_proj_weight, mha.in_proj_bias, mha.out_proj
        self.p = float(mha.dropout)

    def forward(self, query, key=None, value=None, key_padding_mask=None, need_weights=False, attn_mask=None,
                average_attn_weights=True, is_causal=False):
        F = torch.nn.functional
        x = query if self.batch_first else query.transpose(0, 1)
        B, L, E = x.shape
        H = self.num_heads
        d = E // H
        qkv = F.linear(x, self.in_proj_weight, self.in_proj_bias).view(B, L, 3, H, d).permute(2, 0, 3, 1, 4)
        s = (qkv[0] @ qkv[1].transpose(-2, -1)) / math.sqrt(d)
        if attn_mask is not None:
            s = s.masked_fill(attn_mask, float("-inf")) if attn_mask.dtype == torch.bool else s + attn_mask
        if key_padding_mask is not None:
            kpm = key_padding_mask[:, None, None, :]
            s = s.masked_fill(kpm, float("-inf")) if kpm.dtype == torch.bool else s + kpm
        a = F.dropout(s.softmax(-1), self.p, self.training)
        o = self.out_proj((a @ qkv[2]).transpose(1, 2).reshape(B, L, E))
        return (o if self.batch_first else o.transpose(0, 1)), None


def predict(model, X, ctrl_of, conds, blocks, gidx, vocab, gene_ids, pad_id, dev, bs, n_ctrl, mc=False):
    """每个条件用固定的前 n_ctrl 个对照细胞（ctrl_of[c]），返回平均预测 [n_cond, G]；mc=True 时保持 dropout。
    读出基因按 blocks 分块输入（每块 ≤ MAX_SEQ，与训练时的序列长度一致），被扰动基因在读出基因中时每块都带上。"""
    model.train() if mc else model.eval()
    G = X.shape[1]
    out = np.zeros((len(conds), G), np.float32)
    with torch.no_grad():
        for i, c in enumerate(conds):
            p, e = pert_info(c, gidx, vocab)
            ci = ctrl_of[c][:n_ctrl]
            acc, cnt = np.zeros(G), np.zeros(G)
            for blk in blocks:
                cols = np.union1d(blk, [p]) if p >= 0 else blk
                for s in range(0, len(ci), bs):
                    xb = X[ci[s:s + bs]]
                    ids, vals, flags, mask = make_batch(xb, [p] * len(xb), [e] * len(xb), cols, gene_ids, pad_id, dev)
                    with torch.autocast(device_type="cuda", enabled=dev == "cuda"):
                        o = model(ids, vals, flags, src_key_padding_mask=mask)["mlm_output"].float()
                    acc[cols] += o[:, :-1].sum(0).cpu().numpy()
                    cnt[cols] += len(xb)
            out[i] = acc / cnt
    return out


def stage_train(a):
    t0 = time.time()
    out = pathlib.Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    f_out = out / f"fold{a.fold}_seed{a.seed}.npz"
    if f_out.exists() and not a.smoke:
        print("已存在，跳过：", f_out)
        return
    global BATCH, MAX_SEQ, POOL, MC_POOL
    POOL, MC_POOL = a.pool or POOL, a.mc_pool or MC_POOL
    if a.smoke:  # 冒烟测试：小批次、短序列、少量对照细胞
        BATCH, MAX_SEQ, POOL, MC_POOL = 8, 256, 20, 10
    torch.manual_seed(a.seed)
    rng = np.random.default_rng(1000 * a.seed + a.fold)
    dev = os.environ.get("SCGPT_DEVICE") or ("cuda" if torch.cuda.is_available()
                                             else "mps" if torch.backends.mps.is_available() else "cpu")
    vocab = json.loads((pathlib.Path(a.ckpt) / "vocab.json").read_text())
    pad_id = vocab[PAD]
    TG = import_scgpt(pathlib.Path(a.wheel), out / "_pkg")
    X, cond, genes, gene_ids = load_data(pathlib.Path(a.data), vocab)
    gidx = {g: i for i, g in enumerate(genes)}
    sp_ = json.loads(pathlib.Path(a.folds).read_text())[str(a.fold)]
    avail = set(cond)
    split = {k: [c for c in v if c in avail and c != "ctrl"] for k, v in sp_.items()}
    if a.smoke:
        split = {k: v[:8] for k, v in split.items()}
    ctrl_idx = np.where(cond == "ctrl")[0]
    tr_idx = np.where(np.isin(cond, split["train"]))[0]
    va_idx = np.where(np.isin(cond, split["val"]))[0]
    info = {c: pert_info(c, gidx, vocab) for c in set(split["train"]) | set(split["val"]) | set(split["test"])}
    n_none = sum(p < 0 and e < 0 for p, e in info.values())
    logger.info("设备 %s；训练 %d / 验证 %d / 测试 %d 个扰动（%d 个细胞）；无法表示的扰动 %d 个",
                dev, len(split["train"]), len(split["val"]), len(split["test"]), len(tr_idx), n_none)
    model = build_model(TG, pathlib.Path(a.ckpt), vocab, dev)
    if dev == "mps" and a.attn_dropout:
        # 审稿修改（R2-M9 / R3-M3）：用显式实现的注意力替换 nn.MultiheadAttention，从而在 MPS 上保留注意力权重的 dropout
        # （与 CUDA 上的官方设定一致）；权重共享原模块的参数，结果在数值上与原实现相同（dropout 关闭时）
        torch.backends.mha.set_fastpath_enabled(False)
        for layer in model.transformer_encoder.layers:
            layer.self_attn = ManualMHA(layer.self_attn)
        logger.info("MPS：显式注意力实现，注意力权重 dropout 保留（p = %.2f）", model.transformer_encoder.layers[0].self_attn.p)
    elif dev == "mps":
        # MPS 的 scaled_dot_product_attention 不支持 dropout：只关掉注意力权重上的 dropout，
        # 前馈层与残差上的 dropout（0.2）保留，MC dropout 仍然有效（写入 Methods）
        for layer in model.transformer_encoder.layers:
            layer.self_attn.dropout = 0.0
        # 推理时 PyTorch 会尝试嵌套张量快速路径，其中 _nested_tensor_from_mask_left_aligned 在 MPS 上未实现 → 关闭（结果不变）
        model.transformer_encoder.enable_nested_tensor = model.transformer_encoder.use_nested_tensor = False
        model.transformer_encoder.mask_check = False
        logger.info("MPS：注意力权重 dropout 设为 0（其余 dropout 不变）")
    opt = torch.optim.Adam(model.parameters(), lr=LR)
    sched = torch.optim.lr_scheduler.StepLR(opt, 1, gamma=GAMMA)
    scaler = torch.cuda.amp.GradScaler(enabled=dev == "cuda")
    G = X.shape[1]

    def run_epoch(idx, train):
        model.train(train)
        order = rng.permutation(idx)
        if a.smoke:
            order = order[:2 * BATCH]
        if a.bench and train:
            order = order[:a.bench * BATCH]
        tot, n, tb = 0.0, 0, time.time()
        for s in range(0, len(order), BATCH):
            if train and s and s % (100 * BATCH) == 0:
                k = s // BATCH
                logger.info("  批次 %d / %d，%.2f 秒/批次", k, -(-len(order) // BATCH), (time.time() - tb) / k)
            b = order[s:s + BATCH]
            xc = X[rng.choice(ctrl_idx, len(b))]
            pi = [info[c] for c in cond[b]]
            pos, extra = [p for p, _ in pi], [e for _, e in pi]
            keep = np.array(sorted({p for p in pos if p >= 0}), np.int64)
            rest = np.setdiff1d(np.arange(G), keep)
            cols = np.sort(np.concatenate([keep, rng.choice(rest, max(0, min(MAX_SEQ, G) - len(keep)), replace=False)]))
            if train:
                opt.zero_grad()
            loss_b = 0.0
            # 微批次梯度累积：有效批次仍为 BATCH（与教程相同），显存只需 a.micro 个样本的激活
            for m in range(0, len(b), a.micro):
                sl = slice(m, m + a.micro)
                ids, vals, flags, mask = make_batch(xc[sl], pos[sl], extra[sl], cols, gene_ids, pad_id, dev)
                y = torch.as_tensor(X[b[sl]][:, cols], device=dev)
                with torch.set_grad_enabled(train), torch.autocast(device_type="cuda", enabled=dev == "cuda"):
                    o = model(ids, vals, flags, src_key_padding_mask=mask)["mlm_output"][:, :-1]
                    loss = torch.nn.functional.mse_loss(o.float(), y) * (len(y) / len(b))
                if train:
                    scaler.scale(loss).backward()
                loss_b += loss.item()
            if train:
                scaler.unscale_(opt)
                torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
                scaler.step(opt)
                scaler.update()
            tot, n = tot + loss_b * len(b), n + len(b)
        return tot / max(n, 1)

    if a.bench:  # 计时：先跑 2 个批次预热，再计 a.bench 个批次
        n_bench, a.bench = a.bench, 2
        run_epoch(tr_idx, True)
        a.bench = n_bench
        tb = time.time()
        run_epoch(tr_idx, True)
        sb = (time.time() - tb) / a.bench
        n_b = -(-len(tr_idx) // BATCH)
        print(f"计时：{sb:.2f} 秒/批次（批次 {BATCH}，微批次 {a.micro}，序列 {MAX_SEQ + 1}）；训练 {n_b} 批次/epoch "
              f"≈ {sb * n_b / 60:.1f} 分钟/epoch（验证另加约 {len(va_idx) / len(tr_idx) / 3:.0%}）")
        return
    best, best_ep, best_state, start = np.inf, -1, None, 0
    ck = out / f"_resume_fold{a.fold}_seed{a.seed}.pt"  # 每个 epoch 结束写一次，断点续跑（折完成后删除）
    if ck.exists():
        c = torch.load(ck, map_location="cpu", weights_only=False)
        model.load_state_dict(c["model"]); opt.load_state_dict(c["opt"]); sched.load_state_dict(c["sched"])
        best, best_ep, best_state, start = c["best"], c["best_ep"], c["best_state"], c["ep"] + 1
        rng.bit_generator.state = c["rng"]
        torch.set_rng_state(c["torch_rng"])
        logger.info("从断点继续：已完成 %d 个 epoch，最佳 epoch %d（验证 %.4f）", start, best_ep, best)
    for ep in range(start, a.epochs):
        if a.patience and ep - best_ep > a.patience:
            logger.info("早停：验证损失 %d 个 epoch 未下降（最佳 epoch %d）", a.patience, best_ep)
            break
        te = time.time()
        tl = run_epoch(tr_idx, True)
        vl = run_epoch(va_idx, False)
        sched.step()
        if vl < best:
            best, best_ep = vl, ep
            best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
        logger.info("epoch %d：训练 %.4f，验证 %.4f，%.1f 分钟", ep, tl, vl, (time.time() - te) / 60)
        torch.save(dict(model=model.state_dict(), opt=opt.state_dict(), sched=sched.state_dict(), best=best,
                        best_ep=best_ep, best_state=best_state, ep=ep, rng=rng.bit_generator.state,
                        torch_rng=torch.get_rng_state()), ck)
    model.load_state_dict(best_state)
    test = split["test"]
    ctrl_of = {c: rng.choice(ctrl_idx, POOL, replace=len(ctrl_idx) < POOL) for c in test}
    blocks = np.array_split(rng.permutation(G), int(np.ceil(G / MAX_SEQ)))
    tp = time.time()
    P = predict(model, X, ctrl_of, test, blocks, gidx, vocab, gene_ids, pad_id, dev, 2 * a.micro, POOL)
    logger.info("预测（%d 个对照细胞 × %d 块）：%.1f 分钟", POOL, len(blocks), (time.time() - tp) / 60)
    mc = np.stack([predict(model, X, ctrl_of, test, blocks, gidx, vocab, gene_ids, pad_id, dev, 2 * a.micro, MC_POOL, mc=True)
                   for _ in range(MC_T if not a.smoke else 2)])
    U = np.exp(-np.log(mc.var(0) + 1e-8).mean(1)).astype(np.float32)
    np.savez(f_out, conds=np.array(test), pred=P, unc=U, fold=a.fold, seed=a.seed, epochs=a.epochs,
             n_train=len(split["train"]), n_val=len(split["val"]), seconds=time.time() - t0, best_epoch=best_ep, val_loss=best,
             pool=POOL, mc_pool=MC_POOL, mc_t=MC_T, patience=a.patience)
    ck.unlink(missing_ok=True)
    print(f"第 {a.fold} 折 / 种子 {a.seed}：{len(test)} 个测试扰动，最佳 epoch {best_ep}（验证 {best:.4f}），"
          f"用时 {(time.time() - t0) / 60:.1f} 分钟 → {f_out}")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s", datefmt="%H:%M:%S")
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["train"])
    ap.add_argument("--fold", type=int, default=0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--epochs", type=int, default=15)
    ap.add_argument("--data", required=True)
    ap.add_argument("--folds", required=True)
    ap.add_argument("--ckpt", required=True)
    ap.add_argument("--wheel", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--micro", type=int, default=16, help="微批次大小（梯度累积到 BATCH）；T4 / A100-40G 用 16，A100-80G 可用 32")
    ap.add_argument("--patience", type=int, default=0, help="早停：验证损失连续这么多个 epoch 未下降即停止（0 = 不早停）")
    ap.add_argument("--pool", type=int, default=0, help=f"预测用的对照细胞数（0 = 默认 {POOL}）")
    ap.add_argument("--mc-pool", type=int, default=0, help=f"MC dropout 每次用的对照细胞数（0 = 默认 {MC_POOL}）")
    ap.add_argument("--bench", type=int, default=0, help="只计时：跑这么多个训练批次，打印每 epoch 的估计时间后退出")
    ap.add_argument("--attn-dropout", action="store_true", help="MPS 上用显式注意力实现保留注意力 dropout（官方设定）")
    ap.add_argument("--smoke", action="store_true", help="每个划分只取 8 个扰动、每个 epoch 只跑 2 个批次，用于检查流程")
    stage_train(ap.parse_args())
