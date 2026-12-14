"""LaTeX tables in the notation of the paper (seeds pi, blocks rho, relabellings omega, exponent k)."""


def _perm(p):
    return "$[" + ",".join(map(str, p)) + "]$"


def construction_table(seeds, blocks, m, r, caption, label):
    """One row per matched pair: k, block rho_{i,k}, seed pi_{i,k}; the r rows for each k are grouped.
    seeds/blocks are in the order (class i, exponent k)."""
    lines = [r"\begin{table}[ht]", r"\centering\small", r"\caption{" + caption + "}\\label{" + label + "}",
             r"\setlength{\tabcolsep}{4pt}", r"\begin{tabular}{@{}cccl@{}}", r"\toprule",
             r"$k$ & \multicolumn{2}{c}{block $\rho_{i,k}$} & matched seed $\pi_{i,k}$\\", r"\midrule"]
    for k in range(m):
        for i in range(r):
            x = i * m + k
            lines.append((f"${k}$" if i == 0 else "") + f" & $\\rho_{{{i + 1},{k}}}$ & {_perm(blocks[x])} & {_perm(seeds[x])}\\\\")
        if k < m - 1:
            lines.append(r"\addlinespace[2pt]")
    lines += [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
    return "\n".join(lines)


def coverage_table(rows):
    """rows: list of (n, size, source)."""
    lines = [r"\begin{table}[ht]", r"\centering\small",
             r"\caption{Sizes of the compatible sets obtained for $8\le n\le " + str(rows[-1][0]) + r"$.}\label{tab:coverage}",
             r"\begin{tabular}{@{}rrl@{}}", r"\toprule", r"$n$ & size & construction\\", r"\midrule"]
    lines += [f"${n}$ & ${s}$ & {src}\\\\" for n, s, src in rows]
    lines += [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
    return "\n".join(lines)
