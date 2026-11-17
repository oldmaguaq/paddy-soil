import os
import pandas as pd

# ============================================================
# 配置区
# ============================================================
GENE_FOLDER = "B_gene_folder/"   # 基因文件所在文件夹，按需修改

TIMEPOINTS = ["day3", "day15", "day30", "day40", "day43", "day70"]

# 硫形态转化字典：key = "来源形态_目标形态"，value = 参与基因列表
TRANSITION_DICT = {
    'SO4_SO3':   ['sat', 'aprAB'],
    'SO3_H2S':   ['dsrAB'],
    'S2O3_SO4':  ['soxABCDXYZ'],
    'S4O6_S2O3': ['ttrABC'],
    'S2O3_H2S':  ['phsABC'],
    'S_H2S':     ['sreAB', 'CoADR', 'hydADGB'],
    'S2O3_SO3':  ['TST', 'glpE'],
    'SO3_SO4':   ['soeABC', 'SUOX', 'sorAB'],
    'S2O3_S4O6': ['tsdA', 'doxD'],
    'H2S_S':     ['fccAB', 'sqr'],
}

TOP_N       = 3     # 每条转化最多保留前N个类群
MIN_PERCENT = 0.01  # 类群占该转化总表达量的最低比例（1%）

OUTPUT_FILE = "B_sankey_input.csv"
# ============================================================


def load_gene_file(filepath):
    """读取单个基因文件，返回 DataFrame（行=时间点，列=类群）"""
    df = pd.read_csv(filepath, sep="\t", index_col=0)
    return df


def collect_transition_data():
    """
    遍历所有转化，汇总各时间点的类群表达量。
    返回列表，每个元素是一行记录：
    [timepoint, from_form, to_form, taxon, expression]
    """
    # 先把所有文件读进来，key = 基因名（文件名去掉 _metaT.txt）
    gene_data = {}
    if not os.path.isdir(GENE_FOLDER):
        raise FileNotFoundError(f"找不到文件夹: {GENE_FOLDER}")

    for fname in os.listdir(GENE_FOLDER):
        if fname.endswith("_metaT.txt"):
            gene_name = fname.replace("_metaT.txt", "")
            fpath = os.path.join(GENE_FOLDER, fname)
            try:
                gene_data[gene_name] = load_gene_file(fpath)
            except Exception as e:
                print(f"  [警告] 读取 {fname} 失败: {e}")

    print(f"共读取 {len(gene_data)} 个基因文件")

    records = []

    for transition, genes in TRANSITION_DICT.items():
        from_form, to_form = transition.split("_", 1)

        # 找到该转化涉及的、实际存在文件的基因
        available = [g for g in genes if g in gene_data]
        missing   = [g for g in genes if g not in gene_data]
        if missing:
            print(f"  [提示] {transition} 缺少基因文件: {missing}")
        if not available:
            print(f"  [跳过] {transition} 没有任何可用基因文件")
            continue

        # 对多个基因求和（按时间点 × 类群）
        dfs = [gene_data[g].reindex(TIMEPOINTS) for g in available]
        # 对齐列（取并集，缺失填0）
        all_cols = sorted(set().union(*[df.columns.tolist() for df in dfs]))
        summed = sum(df.reindex(columns=all_cols, fill_value=0).fillna(0)
                     for df in dfs)

        for tp in TIMEPOINTS:
            if tp not in summed.index:
                continue

            row = summed.loc[tp]
            total = row.sum()
            if total == 0:
                continue

            # 过滤：去掉占比 < MIN_PERCENT 的类群
            row_filt = row[row / total >= MIN_PERCENT]
            if row_filt.empty:
                continue

            # 保留前 TOP_N
            row_top = row_filt.nlargest(TOP_N)

            for taxon, expr in row_top.items():
                if expr > 0:
                    records.append({
                        "timepoint": tp,
                        "from_form": from_form,
                        "to_form":   to_form,
                        "taxon":     taxon,
                        "expression": expr
                    })

    return records


def main():
    print("=== 开始准备桑基图数据 ===")
    records = collect_transition_data()

    if not records:
        print("警告：没有任何有效数据！请检查基因文件夹和文件名。")
        return

    df_out = pd.DataFrame(records, columns=
                          ["timepoint", "from_form", "to_form", "taxon", "expression"])

    # 时间点排序
    df_out["timepoint"] = pd.Categorical(df_out["timepoint"],
                                         categories=TIMEPOINTS, ordered=True)
    df_out = df_out.sort_values(["timepoint", "from_form", "to_form", "expression"],
                                ascending=[True, True, True, False])

    df_out.to_csv(OUTPUT_FILE, index=False)
    print(f"\n输出文件: {OUTPUT_FILE}")
    print(f"共 {len(df_out)} 条记录，涉及时间点：{df_out['timepoint'].unique().tolist()}")
    print(f"涉及转化：{df_out[['from_form','to_form']].drop_duplicates().values.tolist()}")
    print(f"涉及类群：{sorted(df_out['taxon'].unique().tolist())}")


if __name__ == "__main__":
    main()
