import matplotlib
import pandas as pd

matplotlib.use('TkAgg')  # 或者 'Qt5Agg', 'Agg'
import matplotlib.pyplot as plt
import re

# ================================
# 用户输入文件名
# ================================
file_name = input("请输入 Excel 文件名称（例如：Output.xlsx）: ")
# file_name = "painter_test.xlsx"

# ================================
# 读取 %change 工作表
# ================================
df = pd.read_excel(file_name, sheet_name='%change')

# ================================
# 可自定义参数
# ================================
CUTOFF = 5  # 阈值线位置
FONT_FAMILY = 'arial'  # 字体
FONT_SIZE = 9  # 字体大小
AXIS_LINEWIDTH = 2  # 坐标轴线粗细
CUTOFF_LINEWIDTH = 1.0  # 阈值线粗细
CUTOFF_LINESTYLE = '--'  # 阈值线样式（虚线）
TEXT_OFFSET = 3  # 文本距离柱状图的距离
FIG_WIDTH = 6  # 图片宽度
FIG_HEIGHT = 8  # 图片高度

# ================================
# 按 Accession 分组
# ================================
accession_groups = df.groupby('Accession')

for accession, group in accession_groups:
    # 删除 %change 为 0 的数据
    group = group[group['%change'] != 0].copy()

    if len(group) == 0:
        print(f"{accession} 没有非零数据，跳过")
        continue

    # 按位置排序
    group['start_pos'] = group['Positions'].apply(
        lambda x: int(re.search(r'\[(\d+)-', x).group(1)) if re.search(r'\[(\d+)-', x) else 0
    )
    group = group.sort_values('start_pos').reset_index(drop=True)

    # 创建图形
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))

    # 移除所有边框线
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_visible(False)
    ax.spines['bottom'].set_visible(True)
    ax.spines['bottom'].set_linewidth(AXIS_LINEWIDTH)

    # 隐藏y轴刻度线
    ax.tick_params(axis='y', which='both', left=False)

    # 设置坐标轴范围
    ax.set_xlim(-100, 100)
    ax.set_ylim(0.5, len(group) + 0.5)

    # 绘制每个肽段
    for i, row in group.iterrows():
        x = row['%change']
        color = 'red' if x > 0 else 'blue'
        ax.barh(i + 1, x, color=color, height=0.6)

        # 只标记超过阈值的肽段
        if abs(x) >= CUTOFF:
            # 提取序列和位置信息
            seq = re.search(r'\.(.*?)\.', row['Annotated_Sequence']).group(1)
            start = re.search(r'\[(\d+)-', row['Positions']).group(1)
            end = re.search(r'-(\d+)\]', row['Positions']).group(1)

            # 使用上角标格式
            label_text = f"$\mathregular{{^{{{start}}}{{{seq}}}_{{{end}}}}}$"

            # 添加文本标注
            if x < 0:
                ax.text(x - TEXT_OFFSET, i + 1, label_text,
                        ha='right', va='center', fontfamily=FONT_FAMILY, fontsize=FONT_SIZE)
            else:
                ax.text(x + TEXT_OFFSET, i + 1, label_text,
                        ha='left', va='center', fontfamily=FONT_FAMILY, fontsize=FONT_SIZE)

    # 绘制阈值线
    ax.axvline(x=CUTOFF, color='gray', linestyle=CUTOFF_LINESTYLE, linewidth=CUTOFF_LINEWIDTH)
    ax.axvline(x=-CUTOFF, color='gray', linestyle=CUTOFF_LINESTYLE, linewidth=CUTOFF_LINEWIDTH)

    # 设置坐标轴标签
    ax.set_xlabel('% Change', fontfamily=FONT_FAMILY, fontsize=FONT_SIZE + 2)
    ax.set_ylabel('')  # 移除y轴标签

    # 设置标题
    ax.set_title(accession, fontfamily=FONT_FAMILY, fontsize=FONT_SIZE + 4, pad=15)

    # 设置 x 轴刻度标签
    ax.set_xticks([-100, -50, 0, 50, 100])
    ax.set_xticklabels(['-100', '-50', '0', '50', '100'], fontfamily=FONT_FAMILY)

    # 设置 y 轴刻度（隐藏刻度线和标签）
    ax.set_yticks(range(1, len(group) + 1))
    ax.set_yticklabels([''] * len(group))  # 空标签

    # 设置 x=0 处的纵轴线
    ax.axvline(x=0, color='black', linewidth=AXIS_LINEWIDTH)

    # 将标签移到上方
    ax.text(-50, len(group) + 0.4, 'loss of exposure', ha='center', va='bottom',
            fontfamily=FONT_FAMILY, fontsize=FONT_SIZE + 2, color="blue")
    ax.text(50, len(group) + 0.4, 'gain of exposure', ha='center', va='bottom',
            fontfamily=FONT_FAMILY, fontsize=FONT_SIZE + 2, color="red")

    # 调整布局
    plt.tight_layout()

    # 进一步调整子图位置，为上方标签留出空间
    plt.subplots_adjust(left=0.15, right=0.85, top=0.85, bottom=0.15)

    # 保存图片
    plt.savefig(f"{accession}_exposure_change.png", dpi=300, bbox_inches='tight')
    plt.close()  # 关闭图形
    print(f"已生成: {accession}_exposure_change.png")

print("所有图像已生成完毕！")
