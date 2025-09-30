import os
import pandas as pd
import numpy as np
from collections import defaultdict
from openpyxl import load_workbook
from openpyxl.styles import PatternFill
from openpyxl.formatting.rule import ColorScaleRule


def process_proteomics_data(file_path):
    """
    处理蛋白质组学数据，计算修饰百分比（第一步）
    """
    # 读取Excel文件
    df = pd.read_excel(file_path, sheet_name='Proteins', header=None)

    # 创建一个字典来存储不同accession的数据
    accession_data = defaultdict(list)
    current_accession = None

    # 遍历每一行，按accession分组数据
    for index, row in df.iterrows():
        # 检查是否是accession行（第0列有值且不是表头）
        if pd.notna(row[0]) and index > 0 and row[0] != 'Accession':
            current_accession = row[0]
        elif current_accession and index > 1:  # 跳过表头行
            accession_data[current_accession].append(row.tolist())

    # 创建结果字典
    result_dict = {}

    # 处理每个accession的数据
    for accession, rows in accession_data.items():
        if len(rows) <= 1:  # 只有表头，没有数据
            continue

        # 将数据转换为DataFrame
        header = rows[0]
        data_rows = rows[1:]

        # 创建DataFrame
        df_accession = pd.DataFrame(data_rows, columns=header)

        # 找到需要的列索引
        try:
            seq_col_idx = [i for i, col in enumerate(header) if 'Annotated Sequence' in str(col)][0]
            position_col_idx = [i for i, col in enumerate(header) if 'Positions in Master Proteins' in str(col)][0]
            mod_col_idx = [i for i, col in enumerate(header) if 'Modifications' in str(col)][0]
            abund_col_idx = [i for i, col in enumerate(header) if 'Abundance: F' in str(col)][0]
        except IndexError:
            print(f"Warning: 无法找到必要的列在accession {accession}中")
            continue

        # 按annotated sequence排序
        df_accession = df_accession.sort_values(by=header[seq_col_idx])

        # 按肽段分组计算
        peptide_results = {}

        for seq, group in df_accession.groupby(header[seq_col_idx]):
            # 过滤掉abundance为空的肽段
            valid_rows = group[pd.notna(group.iloc[:, abund_col_idx]) &
                               (group.iloc[:, abund_col_idx] != '') &
                               (group.iloc[:, abund_col_idx] != 'No Quan Values')]

            if len(valid_rows) == 0:
                continue

            # 计算总abundance
            try:
                pep_abundance = sum(float(str(abund).replace(',', ''))
                                    for abund in valid_rows.iloc[:, abund_col_idx]
                                    if str(abund).strip() not in ['', 'No Quan Values'])
            except (ValueError, TypeError):
                continue

            # 计算修饰肽段的abundance
            modi_abundance = 0
            position_info = ""

            for _, row in valid_rows.iterrows():
                modifications = str(row.iloc[mod_col_idx])
                abundance_val = row.iloc[abund_col_idx]
                position_val = str(row.iloc[position_col_idx])

                # 检查是否有指定的修饰
                if ('C4H7O1N1' in modifications or
                        ('Carbamidomethyl' in modifications and
                         any(x in modifications for x in [' [D', ' [E']))):
                    try:
                        modi_abundance += float(str(abundance_val).replace(',', ''))
                    except (ValueError, TypeError):
                        pass

            # 计算修饰百分比
            if pep_abundance > 0:
                modi_percent = (modi_abundance / pep_abundance) * 100
                peptide_results[seq] = {
                    'modification_percent': modi_percent,
                    'positions': position_val
                }

        result_dict[accession] = peptide_results

    return result_dict


def save_initial_results(results, output_file, sheet_name=None, mode='w'):
    """
    保存第一步处理结果到Excel文件
    """
    # 准备数据用于Excel输出
    output_data = []

    for accession, peptides in results.items():
        for peptide, peptide_data in peptides.items():
            output_data.append({
                'Accession': accession,
                'Annotated Sequence': peptide,
                'Positions in Master Proteins': peptide_data['positions'],
                'Modification Percentage': peptide_data['modification_percent']
            })

    if not output_data:
        print("没有找到有效的数据可以保存")
        return False

    # 创建DataFrame
    output_df = pd.DataFrame(output_data)

    if sheet_name is None:
        sheet_name = "Results"

    try:
        if mode == 'a' and os.path.exists(output_file):
            with pd.ExcelWriter(output_file, engine='openpyxl', mode='a') as writer:
                existing_sheets = pd.ExcelFile(output_file).sheet_names
                base_sheet_name = sheet_name
                counter = 1
                while sheet_name in existing_sheets:
                    sheet_name = f"{base_sheet_name}_{counter}"
                    counter += 1
                output_df.to_excel(writer, sheet_name=sheet_name, index=False)
        else:
            output_df.to_excel(output_file, sheet_name=sheet_name, index=False)

        print(f"结果已保存到: {output_file} 的 [{sheet_name}] sheet中")
        return True

    except Exception as e:
        print(f"保存文件时出错: {e}")
        return False


def compare_and_analyze_sheets(excel_file_path, sheet1_name, sheet2_name, output_sheet_name="summary",
                               change_sheet_name="%change"):
    """
    第二步：对比分析两个sheet的数据（peptides-listing功能）
    """
    try:
        # 读取两个sheet的数据
        print(f"\n读取sheet: '{sheet1_name}'")
        df1 = pd.read_excel(excel_file_path, sheet_name=sheet1_name)
        print(f"读取sheet: '{sheet2_name}'")
        df2 = pd.read_excel(excel_file_path, sheet_name=sheet2_name)

        # 标准化列名
        df1.columns = df1.columns.str.strip()
        df2.columns = df2.columns.str.strip()

        # 检查必要的列是否存在
        required_columns = ['Accession', 'Annotated Sequence', 'Modification Percentage']
        for col in required_columns:
            if col not in df1.columns or col not in df2.columns:
                print(f"错误: 缺少必要的列 '{col}'")
                return False

        # 处理Positions列
        positions_col = 'Positions in Master Proteins'
        if positions_col not in df1.columns:
            df1[positions_col] = 'Not specified'
        if positions_col not in df2.columns:
            df2[positions_col] = 'Not specified'

        # 选择需要的列
        selected_cols = ['Accession', 'Annotated Sequence', positions_col, 'Modification Percentage']
        df1_selected = df1[selected_cols].copy()
        df2_selected = df2[selected_cols].copy()

        # 清理数据
        df1_clean = df1_selected.dropna(subset=['Accession', 'Annotated Sequence']).copy()
        df2_clean = df2_selected.dropna(subset=['Accession', 'Annotated Sequence']).copy()

        # 确保数值类型
        df1_clean['Modification Percentage'] = pd.to_numeric(df1_clean['Modification Percentage'],
                                                             errors='coerce').fillna(0)
        df2_clean['Modification Percentage'] = pd.to_numeric(df2_clean['Modification Percentage'],
                                                             errors='coerce').fillna(0)

        # 创建合并键
        df1_clean['Merge_Key'] = df1_clean['Accession'].astype(str) + '|' + df1_clean['Annotated Sequence'].astype(str)
        df2_clean['Merge_Key'] = df2_clean['Accession'].astype(str) + '|' + df2_clean['Annotated Sequence'].astype(str)

        # 处理数据
        all_keys = set(df1_clean['Merge_Key']).union(set(df2_clean['Merge_Key']))
        results = []

        for key in sorted(all_keys):
            row1 = df1_clean[df1_clean['Merge_Key'] == key]
            row2 = df2_clean[df2_clean['Merge_Key'] == key]

            if len(row1) > 0:
                accession = row1.iloc[0]['Accession']
                sequence = row1.iloc[0]['Annotated Sequence']
                positions = row1.iloc[0][positions_col]
            elif len(row2) > 0:
                accession = row2.iloc[0]['Accession']
                sequence = row2.iloc[0]['Annotated Sequence']
                positions = row2.iloc[0][positions_col]
            else:
                continue

            mod_percent_1 = row1.iloc[0]['Modification Percentage'] if len(row1) > 0 else 0
            mod_percent_2 = row2.iloc[0]['Modification Percentage'] if len(row2) > 0 else 0
            percent_change = mod_percent_1 - mod_percent_2

            result_row = {
                'Merge_Key': key,
                'Accession': accession,
                'Annotated_Sequence': sequence,
                'Positions': positions,
                f'{sheet1_name}_Modification_Percentage': mod_percent_1,
                f'{sheet2_name}_Modification_Percentage': mod_percent_2,
                '%change': percent_change
            }
            results.append(result_row)

        # 创建DataFrame并过滤
        intermediate_df = pd.DataFrame(results)
        mod_percent_col1 = f'{sheet1_name}_Modification_Percentage'
        mod_percent_col2 = f'{sheet2_name}_Modification_Percentage'

        intermediate_df[mod_percent_col1] = pd.to_numeric(intermediate_df[mod_percent_col1], errors='coerce').fillna(0)
        intermediate_df[mod_percent_col2] = pd.to_numeric(intermediate_df[mod_percent_col2], errors='coerce').fillna(0)

        filter_condition = (intermediate_df[mod_percent_col1] > 0) | (intermediate_df[mod_percent_col2] > 0)
        filtered_df = intermediate_df[filter_condition].copy()

        # 提取关键信息
        change_data = []
        for _, row in filtered_df.iterrows():
            change_row = {
                'Accession': row['Accession'],
                'Annotated_Sequence': row['Annotated_Sequence'],
                'Positions': row['Positions'],
                '%change': round(row['%change'], 1),
                f'{sheet1_name}_Modification_Percentage': round(row[mod_percent_col1], 1),
                f'{sheet2_name}_Modification_Percentage': round(row[mod_percent_col2], 1)
            }
            change_data.append(change_row)

        change_df = pd.DataFrame(change_data)
        change_df_sorted = change_df.sort_values(['Accession', 'Annotated_Sequence'])

        # 保存结果
        with pd.ExcelWriter(excel_file_path, engine='openpyxl', mode='a', if_sheet_exists='replace') as writer:
            filtered_df.to_excel(writer, sheet_name=output_sheet_name, index=False)
            change_df_sorted.to_excel(writer, sheet_name=change_sheet_name, index=False)

        # 应用格式美化
        format_excel_sheet(excel_file_path, change_sheet_name)

        return True

    except Exception as e:
        print(f"对比分析时出错: {e}")
        return False


def format_excel_sheet(excel_file_path, sheet_name="%change"):
    """
    美化Excel sheet的格式
    """
    try:
        workbook = load_workbook(excel_file_path)
        if sheet_name not in workbook.sheetnames:
            return False

        worksheet = workbook[sheet_name]

        # 设置列宽
        column_widths = {'A': 12, 'B': 48, 'C': 21, 'D': 12, 'E': 12, 'F': 12}
        for col, width in column_widths.items():
            worksheet.column_dimensions[col].width = width

        # 设置数字格式
        for row_idx in range(2, worksheet.max_row + 1):
            for col_idx in range(4, worksheet.max_column + 1):  # 从第4列开始是数值列
                cell = worksheet.cell(row=row_idx, column=col_idx)
                if isinstance(cell.value, (int, float)):
                    cell.number_format = '0.0'

        # 设置条件格式
        color_scale_rule = ColorScaleRule(
            start_type='num', start_value=-100, start_color='0000FF',
            mid_type='num', mid_value=0, mid_color='FFFFFF',
            end_type='num', end_value=100, end_color='FF0000'
        )

        change_col_letter = 'D'  # %change列
        data_range = f"{change_col_letter}2:{change_col_letter}{worksheet.max_row}"
        worksheet.conditional_formatting.add(data_range, color_scale_rule)

        workbook.save(excel_file_path)
        workbook.close()
        return True

    except Exception as e:
        print(f"格式美化时出错: {e}")
        return False


def main():
    """
    主程序：整合两个步骤的完整流程
    """
    print("=" * 60)
    print("蛋白质组学数据分析工具 - 完整流程")
    print("=" * 60)

    # 用户输入
    input_file = input("请输入实验组文件路径: ").strip()
    ctrl_file = input("请输入对照组文件路径: ").strip()
    output_file = input("请输入输出文件名称，注意添加xlsx后缀名: ").strip()

    if not output_file.endswith('.xlsx'):
        output_file += '.xlsx'

    # 第一步：处理原始数据
    print("\n" + "=" * 50)
    print("第一步：处理原始蛋白质组学数据")
    print("=" * 50)

    try:
        input_results = process_proteomics_data(input_file)
        ctrl_results = process_proteomics_data(ctrl_file)

        # 保存第一步结果
        save_success1 = save_initial_results(input_results, output_file,
                                             sheet_name=os.path.basename(input_file).replace('.xlsx', ''),
                                             mode='w')
        save_success2 = save_initial_results(ctrl_results, output_file,
                                             sheet_name=os.path.basename(ctrl_file).replace('.xlsx', ''),
                                             mode='a')

        if not (save_success1 and save_success2):
            print("第一步保存失败，无法继续第二步")
            return

        # 统计信息
        input_peptides = sum(len(peptides) for peptides in input_results.values())
        ctrl_peptides = sum(len(peptides) for peptides in ctrl_results.values())

        print(f"\n✅ 第一步完成!")
        print(f"实验组: {len(input_results)} 个accession, {input_peptides} 个肽段")
        print(f"对照组: {len(ctrl_results)} 个accession, {ctrl_peptides} 个肽段")

    except Exception as e:
        print(f"第一步处理失败: {e}")
        return

    # 第二步：对比分析
    print("\n" + "=" * 50)
    print("第二步：对比分析数据")
    print("=" * 50)

    sheet1_name = os.path.basename(input_file).replace('.xlsx', '')
    sheet2_name = os.path.basename(ctrl_file).replace('.xlsx', '')

    success = compare_and_analyze_sheets(output_file, sheet1_name, sheet2_name)

    if success:
        print(f"\n🎉 所有处理完成!")
        print(f"💡 生成的文件: {output_file}")
        print(f"包含以下sheet:")
        print(f"  1. '{sheet1_name}': 实验组数据")
        print(f"  2. '{sheet2_name}': 对照组数据")
        print(f"  3. 'summary': 完整对比数据")
        print(f"  4. '%change': 美化后的关键信息")
    else:
        print("\n❌ 第二步处理失败")


if __name__ == "__main__":
    main()