# ModiHunter
For the analysis of GEE-labeled Footprinting MS

Thanks for DeepSeek Helping me Writing This Code, It is Really Smart and helpful. After searching peptides through Proteome Discoverer, this two codes assist to sorting, caculate and draw figures. 

## Data_processer
Firstly, user can run "Data_processer.py" to sort the results and caculate %change value for each peptide. The summary results will be listed in Sheet4 named "%change". In this sheet, "Accession" means the protein interested, "Annotated_Sequence" means peptides through trpsin-digestion, "Positions" means residues number region mapping to your input sequence, "%change" is caculated by the formula --- %change = %modified[ex] - %modified[ctrl], "*_Modification_Percentage" is caculated by the formula --- %modified = ∑Modification Abundances/∑Abundances. And the modification includes GEE and its hydrolysis product.

To run "Data_processer.py":  
$ python3 Data_processer.py

Then input your experimental group, control group and the output file name, like:  
$ 请输入实验组文件路径: ex.xlsx  
$ 请输入对照组文件路径: ctrl.xlsx  
$ 请输入输出文件名称，注意添加xlsx后缀名: ex-ctrl.xlsx  

## Results_painter
Secondly, use the output file, like "ex-ctrl.xlsx", to generate figures for each Accession. run the command:  
$ python3 Results_painter.py  
Define the input file name, like:  
$ 请输入 Excel 文件名称（例如：Output.xlsx）: ex-ctrl.xlsx
