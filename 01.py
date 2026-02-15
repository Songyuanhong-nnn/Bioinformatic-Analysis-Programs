import pandas as pd
import os
import argparse
import glob
import re
import datetime
import sys
from tqdm import tqdm
from openpyxl.styles import Font, Alignment, Border, Side, PatternFill

# 首先检查是否有 --clear-log 参数
if "--clear-log" in sys.argv:
    import shutil
    log_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "log")
    if os.path.exists(log_dir):
        # 删除目录中的所有文件
        for file in os.listdir(log_dir):
            file_path = os.path.join(log_dir, file)
            if os.path.isfile(file_path):
                try:
                    os.remove(file_path)
                except PermissionError:
                    print(f"⚠️  无法删除文件（可能被占用）: {file_path}")
        print(f"✅ 所有日志文件已清空: {log_dir}")
    else:
        print(f"⚠️  日志目录不存在: {log_dir}")
    exit(0)

class Logger:
    def __init__(self, log_dir=None):
        # 如果没有指定日志目录，使用程序所在目录的 log 文件夹
        if log_dir is None:
            log_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "log")
        
        # 创建 log 文件夹（如果不存在）
        os.makedirs(log_dir, exist_ok=True)
        
        # 生成带日期时间的日志文件名
        timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
        log_filename = f"log_{timestamp}.txt"
        self.log_path = os.path.join(log_dir, log_filename)
        
        # 打开日志文件
        self.log_file = open(self.log_path, 'w', encoding='utf-8')
        
        # 保存原始的 print 函数
        self.original_print = print
        
        # 保存原始的 sys.stdout
        self.original_stdout = sys.stdout
        
        # 重定向 sys.stdout
        sys.stdout = self
        
        # 直接使用原始的 print 函数打印初始化消息
        self.original_print(f"日志文件已创建: {self.log_path}")
        
        # 同时写入到日志文件
        self.log_file.write(f"日志文件已创建: {self.log_path}\n")
        self.log_file.flush()
    
    def write(self, message):
        # 写入到控制台
        self.original_stdout.write(message)
        
        # 写入到日志文件
        if message.strip():  # 只写入非空消息
            self.log_file.write(message)
            self.log_file.flush()
    
    def flush(self):
        # 确保控制台输出被刷新
        self.original_stdout.flush()
        
        # 确保日志文件被刷新
        self.log_file.flush()
    
    def close(self):
        # 恢复原始的 sys.stdout
        sys.stdout = self.original_stdout
        
        # 关闭日志文件
        self.log_file.close()

# 初始化日志系统
logger = Logger()

# 打印带时间戳的消息
def print_with_time(message):
    current_time = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{current_time}] {message}")

def get_target_names(paths):
    names = set()
    if not paths: return names
    total_files = 0
    for p in paths:
        if os.path.isdir(p):
            fna_files = glob.glob(os.path.join(p, "*.fna"))
            total_files += len(fna_files)
            for f in fna_files:
                name = os.path.splitext(os.path.basename(f))[0]
                names.add(name)
        elif os.path.isfile(p) and p.endswith('.fna'):
            total_files += 1
            name = os.path.splitext(os.path.basename(p))[0]
            names.add(name)
    print_with_time(f"📁 从输入路径中找到 {total_files} 个 .fna 文件，提取到 {len(names)} 个唯一样本名称")
    return names

def is_match(sample_name, ref_set):
    # 提取样本名称中的GCF编号部分（GCF_加数字）
    def extract_gcf_id(name):
        # 匹配 GCF_ 开头，后面跟数字，忽略后续的分隔符和版本号
        # 支持下划线、点号、空格等不同分隔符
        # 使用re.search而不是re.match，确保能匹配字符串中任何位置的GCF_
        match = re.search(r'(GCF_\d+)', str(name), re.IGNORECASE)
        if match:
            return match.group(1).upper()
        return None
    
    sample_str = str(sample_name).strip()
    ref_strs = [str(ref).strip() for ref in ref_set]
    
    # 首先尝试GCF ID匹配
    sample_gcf = extract_gcf_id(sample_name)
    if sample_gcf:
        for ref in ref_set:
            ref_gcf = extract_gcf_id(ref)
            if ref_gcf and sample_gcf == ref_gcf:
                return True
    
    # 如果没有GCF ID，尝试直接字符串匹配
    if sample_str in ref_strs:
        return True
    
    return False

def process_pangenome(input_path, output_name, r_paths, nr_paths, shutdown=False, keep=None, filter_mode="simple", blue_mode="strict", no_confirm=False, gene_search=None, matrix_path=None):
    try:
        # 确保使用全局导入的os模块
        global os
        
        # 路径自动识别与输出设定
        if os.path.isdir(input_path):
            all_csvs = glob.glob(os.path.join(input_path, "*.csv"))
            out_dir = input_path
        elif os.path.isfile(input_path):
            all_csvs = [input_path]
            out_dir = os.path.dirname(input_path)
        else:
            print_with_time(f"❌ 错误：路径 '{input_path}' 不存在")
            return
        
        if not all_csvs:
            print_with_time("⚠️ 未找到任何 CSV 文件")
            return
        
        # 列出所有找到的CSV文件名字
        print_with_time(f"📊 总共找到 {len(all_csvs)} 个 CSV 文件需要处理")
        for csv_file in all_csvs:
            print_with_time(f"   • {os.path.basename(csv_file)}")
        
        final_output_path = os.path.join(out_dir, output_name if output_name.endswith('.xlsx') else output_name + ".xlsx")
        
        # 检查输出文件是否被占用
        if os.path.exists(final_output_path):
            try:
                # 尝试以写模式打开文件，如果成功则关闭，否则抛出异常
                with open(final_output_path, 'a'):
                    pass
                print_with_time(f"🔄 检测到同名文件，将自动覆盖: {os.path.basename(final_output_path)}")
            except PermissionError:
                print_with_time(f"❌ 错误：输出文件 '{final_output_path}' 已被打开或占用，请关闭该文件后重试。")
                return
        
        # 提取参考样本名称
        ref_fna_names = get_target_names(r_paths)
        nref_fna_names = get_target_names(nr_paths)
        use_r, use_nr = len(ref_fna_names) > 0, len(nref_fna_names) > 0

        sample_gene_map = {}
        all_genes_union = set()
        must_red_genes = set() # 只要参考组有内容，就记入此集合
        all_sample_cols = set()  # 所有表格中的样本列名集合

        print_with_time(f"📂 正在扫描原始表格并根据‘单元格内容’锁定基因...")
        # 总共找到的CSV文件数量已经在前面列出，这里不再重复
        
        total_samples_found = 0
        gene_sequence_map = {}  # 存储基因名字到序列的映射，用于识别不同序列的同名基因
        all_genes_set = set()  # 存储所有表格第一列的所有基因，无论是否在样本中出现
        
        for file in tqdm(all_csvs, desc="处理CSV"):
            # 读取时强制所有列为字符串，防止数值干扰
            df = pd.read_csv(file, dtype=str)
            gene_col = df.columns[0]
            # 清洗第一列基因名
            df[gene_col] = df[gene_col].str.strip()
            
            # 提取所有基因名，无论是否在样本中出现
            for gene_name in df[gene_col]:
                if gene_name.strip():  # 只添加非空基因名
                    all_genes_set.add(gene_name)
            
            # 确定样本列的起始位置
            if "Avg group size nuc" in df.columns:
                idx = df.columns.get_loc("Avg group size nuc") + 1
            elif "Avg sequences per isolate" in df.columns:
                idx = df.columns.get_loc("Avg sequences per isolate") + 1
            else:
                # 如果没有"Avg group size nuc"或"Avg sequences per isolate"列，从第二列开始作为样本列
                idx = 1
            
            # 获取所有列，不仅仅是以"GC"开头的列
            sample_cols = [c for c in df.columns[idx:]]
            all_sample_cols.update(sample_cols)
            total_samples_found += len(sample_cols)
            
            for col in sample_cols:
                # --- 核心判定逻辑：非空即存在 ---
                # 过滤掉 NaN 和 纯空格的单元格
                present_mask = df[col].notna() & (df[col].str.strip() != "")
                
                # 根据 filter_mode 决定基因的唯一标识
                for idx in df[present_mask].index:
                    gene_name = df.loc[idx, gene_col]
                    sequence = df.loc[idx, col].strip()
                    
                    # 根据 filter_mode 决定基因的唯一标识
                    if filter_mode == "simple":
                        # simple模式：只考虑基因名字，不考虑序列是否不同
                        gene_key = gene_name
                    else:
                        # strict模式：考虑具体序列，序列不同就算不同基因
                        gene_key = (gene_name, sequence)
                    
                    # 更新矩阵归属映射
                    sample_gene_map.setdefault(col, set()).add(gene_key)
                
                # 如果当前列是参考样本，则该基因属于“标红名单”
                # -r 模式：匹配到的样本标红
                # -!r 模式：未匹配到的样本标红
                is_target = False
                if use_r:
                    # -r 模式：只有匹配到ref_fna_names的样本才标红
                    is_target = is_match(col, ref_fna_names)
                elif use_nr:
                    # -!r 模式：只有未匹配到nref_fna_names的样本才标红
                    is_target = not is_match(col, nref_fna_names)
                
                if is_target:
                    # 标红名单也需要根据 filter_mode 决定基因的唯一标识
                    for idx in df[present_mask].index:
                        gene_name = df.loc[idx, gene_col]
                        sequence = df.loc[idx, col].strip()
                        
                        # 根据 filter_mode 决定基因的唯一标识
                        if filter_mode == "simple":
                            gene_key = gene_name
                        else:
                            gene_key = (gene_name, sequence)
                        
                        must_red_genes.add(gene_key)
        
        # 处理基因名字，区分不同序列的同名基因
        all_genes_union = set()
        if filter_mode == "simple":
            # simple模式：使用所有表格第一列的所有基因名
            all_genes_union = all_genes_set
        else:
            # strict模式：使用sample_gene_map中的基因（基因名+序列）
            for col in sample_gene_map:
                all_genes_union.update(sample_gene_map.get(col, set()))
        
        # 分析同名基因的不同序列（仅在 strict 模式下）
        if filter_mode == "strict":
            gene_name_map = {}  # 存储基因名字到具体基因的映射
            for gene_tuple in all_genes_union:
                gene_name, sequence = gene_tuple
                gene_name_map.setdefault(gene_name, []).append(gene_tuple)
            
            # 识别有多个序列的基因
            multi_sequence_genes = {name: genes for name, genes in gene_name_map.items() if len(genes) > 1}
        else:
            # simple模式：基因名就是唯一标识，不需要分析序列
            # 合并相同基因名的基因
            gene_name_set = set()
            for gene_key in all_genes_union:
                gene_name_set.add(gene_key)
            
            # 重新构建 all_genes_union，只包含唯一的基因名
            all_genes_union = gene_name_set
            multi_sequence_genes = {}
        
        # 只打印关键统计信息
        print_with_time(f"✅ 扫描完成：从 {len(all_csvs)} 个文件中提取了 {len(all_genes_union)} 个唯一基因，找到 {len(all_sample_cols)} 个唯一样本列")

        # 构建 0/1 矩阵
        sorted_genes = sorted(list(all_genes_union))
        initial_samples = sorted(all_sample_cols)  # 使用所有表格的样本列，而不仅仅是sample_gene_map中的
        
        # 确保所有样本名字都被包含
        if not initial_samples:
            print_with_time(f"⚠️ 警告：未找到任何样本数据，请检查输入文件格式。")
            return
        
        # 根据参数类型处理目标列和其他列
        # -r 模式：
        #   target_cols = 匹配参考样本的样本（标红）
        #   other_cols = 未匹配参考样本的样本
        #   标蓝条件：target_cols全1且other_cols全0
        #
        # -!r 模式：
        #   target_cols = 未匹配参考样本的样本（标红）
        #   other_cols = 匹配参考样本的样本
        #   标蓝条件：target_cols全1且other_cols全0
        if use_r:
            matched_samples = [s for s in initial_samples if is_match(s, ref_fna_names)]
            unmatched_samples = [s for s in initial_samples if s not in matched_samples]
            target_cols = matched_samples  # -r 模式：目标列是匹配的样本（标红）
            other_cols = unmatched_samples  # -r 模式：其他列是未匹配的样本
        elif use_nr:
            matched_samples = [s for s in initial_samples if is_match(s, nref_fna_names)]
            unmatched_samples = [s for s in initial_samples if s not in matched_samples]
            target_cols = unmatched_samples  # -!r 模式：目标列是未匹配的样本（标红）
            other_cols = matched_samples  # -!r 模式：其他列是匹配的样本
        else:
            target_cols = []
            other_cols = initial_samples
        
        # 排序样本列：标红的样本列排在左边，白色的样本列排在右边
        def get_sample_sort_key(sample):
            # 标红的样本优先级高，排在左边
            if sample in target_cols:
                return (0, sample)
            else:
                return (1, sample)
        
        sorted_samples = sorted(initial_samples, key=get_sample_sort_key)
        
        # 简化样本信息输出，只显示关键统计
        print_with_time(f"🔬 数据统计：")
        print_with_time(f"   • 唯一基因数量：{len(sorted_genes)} 个")
        print_with_time(f"   • 唯一有效样本数量：{len(sorted_samples)} 个")
        
        # 添加详细的样本匹配统计信息
        if use_r:
            print_with_time(f"\n🔍 正向参考组 (-r) 样本匹配统计：")
            print_with_time(f"   • 输入的参考样本总数：{len(ref_fna_names)} 个（来自输入的 .fna 文件）")
            print_with_time(f"   • 表格中找到的样本总数：{len(sorted_samples)} 个（来自所有 CSV 文件）")
            
            # 统计匹配情况
            matched_samples = [s for s in sorted_samples if is_match(s, ref_fna_names)]
            unmatched_ref_samples = [ref for ref in ref_fna_names if not any(is_match(s, {ref}) for s in sorted_samples)]
            
            print_with_time(f"   • 成功匹配的样本：{len(matched_samples)} 个（表格中的样本与参考样本匹配）")
            print_with_time(f"   • 未匹配到的参考样本：{len(unmatched_ref_samples)} 个（参考样本未在表格中找到对应项）")
            print_with_time(f"   • 表格中未匹配的样本：{len(sorted_samples) - len(matched_samples)} 个（表格中的样本未与任何参考样本匹配）")
            
            if unmatched_ref_samples:
                print_with_time(f"   • 未找到的参考样本前5个：{', '.join(unmatched_ref_samples[:5])}{'...' if len(unmatched_ref_samples) > 5 else ''}")
                
        elif use_nr:
            print_with_time(f"\n🔍 反向参考组 (-!r) 样本匹配统计：")
            print_with_time(f"   • 输入的参考样本总数：{len(nref_fna_names)} 个（来自输入的 .fna 文件）")
            print_with_time(f"   • 表格中找到的样本总数：{len(sorted_samples)} 个（来自所有 CSV 文件）")
            
            # 统计匹配情况
            matched_samples = [s for s in sorted_samples if is_match(s, nref_fna_names)]
            unmatched_nref_samples = [ref for ref in nref_fna_names if not any(is_match(s, {ref}) for s in sorted_samples)]
            
            print_with_time(f"   • 成功匹配的样本：{len(matched_samples)} 个（表格中的样本与参考样本匹配）")
            print_with_time(f"   • 未匹配到的参考样本：{len(unmatched_nref_samples)} 个（参考样本未在表格中找到对应项）")
            print_with_time(f"   • 表格中未匹配的样本：{len(sorted_samples) - len(matched_samples)} 个（表格中的样本未与任何参考样本匹配）")
            print_with_time(f"   • 标红样本数量：{len(sorted_samples) - len(matched_samples)} 个（未匹配到参考样本的样本将被标红）")
            
            if unmatched_nref_samples:
                print_with_time(f"   • 未找到的参考样本前5个：{', '.join(unmatched_nref_samples[:5])}{'...' if len(unmatched_nref_samples) > 5 else ''}")
        
        # 预计算每个组的基因集合，以加速蓝色行判断
        print_with_time(f"\n🔄 正在预计算基因集合...")
        
        # 构建参考组和非参考组的基因集合
        ref_genes = set()
        other_genes = set()
        
        if use_r:
            # -r 模式：参考组是target_cols（匹配的样本），非参考组是other_cols（未匹配的样本）
            for col in target_cols:
                ref_genes.update(sample_gene_map.get(col, set()))
            for col in other_cols:
                other_genes.update(sample_gene_map.get(col, set()))
        elif use_nr:
            # -!r 模式：参考组是target_cols（未匹配的样本），非参考组是other_cols（匹配的样本）
            for col in target_cols:
                ref_genes.update(sample_gene_map.get(col, set()))
            for col in other_cols:
                other_genes.update(sample_gene_map.get(col, set()))
        
        # 构建基因名集合
        if filter_mode == "simple":
            # simple模式：基因键是字符串（基因名）
            ref_gene_names = ref_genes
            other_gene_names = other_genes
        else:
            # strict模式：基因键是元组（基因名, 序列）
            ref_gene_names = {g[0] for g in ref_genes}
            other_gene_names = {g[0] for g in other_genes}
        
        print_with_time(f"   • 参考组基因数量：{len(ref_genes)} 个")
        print_with_time(f"   • 非参考组基因数量：{len(other_genes)} 个")
        print_with_time(f"   • 参考组基因名数量：{len(ref_gene_names)} 个")
        print_with_time(f"   • 非参考组基因名数量：{len(other_gene_names)} 个")
        
        # 计算每个基因的行类型（用于排序）
        # 行类型优先级：蓝色行 > 红色行 > 白色行
        def get_row_type(gene_key):
            # 根据 filter_mode 提取基因名和序列
            if filter_mode == "simple":
                # simple模式：基因键是字符串（基因名）
                gene_name = gene_key
                sequence = None
            else:
                # strict模式：基因键是元组（基因名, 序列）
                gene_name, sequence = gene_key
            
            # 检查是否为蓝色行
            is_blue = False
            t_vals = []
            o_vals = []
            if target_cols and other_cols:
                # 获取基因在目标列和其他列中的值
                t_vals = [1 if gene_key in sample_gene_map.get(col, set()) else 0 for col in target_cols]
                o_vals = [1 if gene_key in sample_gene_map.get(col, set()) else 0 for col in other_cols]
                
                # 蓝色行条件：
                # 无论使用 -r 还是 -!r，标蓝条件都是所有标红列都是1，所有非标红列都是0
                if blue_mode == "strict":
                    # 严格模式：所有列都必须满足条件
                    # 统一逻辑：所有目标列（标红的列）都是1，所有非目标列都是0
                    all_target_1 = all(v == 1 for v in t_vals)
                    all_other_0 = all(v == 0 for v in o_vals)
                    is_blue = all_target_1 and all_other_0
                elif blue_mode == "loose":
                    # 宽松模式：大多数列满足条件即可
                    # 统一逻辑：大多数目标列（标红的列）都是1，大多数非目标列都是0
                    if t_vals and o_vals:
                        target_1_count = sum(v == 1 for v in t_vals)
                        other_0_count = sum(v == 0 for v in o_vals)
                        is_blue = (target_1_count >= len(t_vals) * 0.8) and (other_0_count >= len(o_vals) * 0.8)
                elif blue_mode == "target":
                    # 目标模式：只关注目标列，忽略非目标列的要求
                    # 统一逻辑：所有目标列（标红的列）都是1
                    is_blue = all(v == 1 for v in t_vals) if t_vals else False
            else:
                # 如果没有目标列或其他列，默认为非蓝色行
                is_blue = False
            
            # 检查是否为蓝色行
            if is_blue:
                if filter_mode == "strict":
                    # 严格模式：考虑具体序列，序列不同就算不同基因
                    # 蓝色行判断：基因在参考组中存在，在非参考组中不存在
                    # 检查非参考组中是否有相同序列的基因
                    has_same_sequence_in_other = False
                    if use_r:
                        # -r 模式：检查非参考组（other_cols）中是否有相同序列的基因
                        for col in other_cols:
                            if gene_key in sample_gene_map.get(col, set()):
                                has_same_sequence_in_other = True
                                break
                    elif use_nr:
                        # -!r 模式：检查非参考组（target_cols）中是否有相同序列的基因
                        for col in target_cols:
                            if gene_key in sample_gene_map.get(col, set()):
                                has_same_sequence_in_other = True
                                break
                    if not has_same_sequence_in_other:
                        return 0  # 蓝色行，优先级最高
                else:
                    # 简单模式：只考虑矩阵值
                    return 0  # 蓝色行，优先级最高
            
            # 检查是否为红色行
            if gene_key in must_red_genes:
                return 1  # 红色行，优先级次之
            
            # 白色行
            return 2  # 白色行，优先级最低
        
        # 根据行类型排序基因
        # 排序优先级：蓝色行 > 红色行 > 白色行，相同类型按基因名排序
        print_with_time(f"\n🔄 正在计算基因行类型并排序...")
        print_with_time(f"   • 总基因数：{len(all_genes_union)} 个")
        
        # 预计算所有基因的行类型以提高性能
        gene_row_types = {}
        for gene in tqdm(all_genes_union, desc="计算行类型"):
            gene_row_types[gene] = get_row_type(gene)
        
        # 根据行类型排序基因
        # 排序优先级：蓝色行 > 红色行 > 白色行，相同类型按基因名排序
        print_with_time(f"🔄 正在排序基因...")
        sorted_genes = sorted(list(all_genes_union), key=lambda g: (gene_row_types[g], g))
        print_with_time(f"✅ 基因排序完成")
        
        # 打印排序结果统计
        blue_count = sum(1 for g in gene_row_types.values() if g == 0)
        red_count = sum(1 for g in gene_row_types.values() if g == 1)
        white_count = sum(1 for g in gene_row_types.values() if g == 2)
        print_with_time(f"\n📊 基因排序结果：")
        print_with_time(f"   • 蓝色行（严格筛选）：{blue_count} 个")
        print_with_time(f"   • 红色行（参考相关）：{red_count} 个")
        print_with_time(f"   • 白色行（其他基因）：{white_count} 个")
        
        # 根据用户选择过滤基因
        if keep:
            print_with_time(f"\n🔍 根据用户选择过滤基因：")
            print_with_time(f"   • 保留的颜色：{', '.join(keep)}")
            
            # 过滤基因
            filtered_genes = []
            for gene in sorted_genes:
                row_type = get_row_type(gene)
                if (row_type == 0 and "blue" in keep) or \
                   (row_type == 1 and "red" in keep) or \
                   (row_type == 2 and "white" in keep):
                    filtered_genes.append(gene)
            
            print_with_time(f"   • 过滤前基因数量：{len(sorted_genes)} 个")
            print_with_time(f"   • 过滤后基因数量：{len(filtered_genes)} 个")
            sorted_genes = filtered_genes
            
            # 如果过滤后没有基因，退出
            if not sorted_genes:
                print_with_time(f"⚠️  过滤后没有基因，程序将退出")
                return
        
        # 为标蓝基因创建样本总结文件
        blue_genes_samples = []
        for gene in sorted_genes:
            row_type = get_row_type(gene)
            if row_type == 0:  # 蓝色行
                # 收集基因存在的样本
                present_samples = []
                for sample in sorted_samples:
                    if gene in sample_gene_map.get(sample, set()):
                        present_samples.append(sample)
                
                if present_samples:
                    # 根据 filter_mode 格式化基因名
                    if filter_mode == "simple":
                        gene_display = gene
                    else:
                        gene_name, sequence = gene
                        gene_display = f"{gene_name}({sequence})"
                    
                    blue_genes_samples.append((gene_display, present_samples))
        
        # 创建标蓝基因样本总结文件
        if blue_genes_samples:
            blue_summary_path = os.path.join(out_dir, "blue_genes_samples_summary.txt")
            with open(blue_summary_path, 'w', encoding='utf-8') as f:
                f.write("# 标蓝基因样本总结文件\n")
                f.write("# 格式：基因名 -> 存在的样本列表\n")
                f.write(f"# 生成时间：{datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
                f.write(f"# 总标蓝基因数：{len(blue_genes_samples)}\n\n")
                
                for gene_display, samples in blue_genes_samples:
                    samples_str = ", ".join(samples)
                    f.write(f"{gene_display} -> {samples_str}\n")
            
            print_with_time(f"📄 已创建标蓝基因样本总结文件：{blue_summary_path}")
            print_with_time(f"   • 包含 {len(blue_genes_samples)} 个标蓝基因的样本信息")
        
        # 询问用户是否继续后续操作
        print_with_time(f"\n🔍 统计完成，准备生成Excel文件")
        if not no_confirm:
            user_input = input("是否继续生成Excel文件？(y/n): ")
            if user_input.lower() not in ['y', 'yes']:
                print_with_time(f"⚠️  用户选择取消，程序将退出")
                return
        else:
            print_with_time(f"🔄 跳过用户确认，直接生成Excel文件")
        
        # 构建矩阵数据，根据filter_mode决定是否区分序列
        matrix_data = {}
        for s in sorted_samples:
            matrix_data[s] = []
            for g in sorted_genes:
                if g in sample_gene_map.get(s, set()):
                    # 直接显示1，不需要序列标识符，因为基因部分已经区分了
                    matrix_data[s].append(1)
                else:
                    matrix_data[s].append(0)
        # 根据filter_mode决定索引格式
        if filter_mode == "simple":
            # simple模式：只使用基因名作为索引，不区分序列
            gene_names = [g for g in sorted_genes]
        else:
            # strict模式：使用基因名(序列标识符)作为索引，区分不同序列的相同基因
            gene_names = [f"{g[0]}{g[1]}" for g in sorted_genes]
        mix_df = pd.DataFrame(matrix_data, index=gene_names)

        # 计算统计并合并
        # 计算每个基因的存在比例（忽略序列信息）
        def calculate_presence_ratio(row):
            presence_count = 0
            for val in row:
                if isinstance(val, str) and val.startswith('1*'):
                    presence_count += 1
            return presence_count / len(row)
        
        mix_df['Ratio_Per_Gene'] = mix_df.apply(calculate_presence_ratio, axis=1)
        
        # 计算每个样本的存在比例
        stats_row = {}
        for col in mix_df.columns:
            if col != 'Ratio_Per_Gene':
                presence_count = 0
                for val in mix_df[col]:
                    if isinstance(val, str) and val.startswith('1*'):
                        presence_count += 1
                stats_row[col] = presence_count / len(mix_df)
        stats_row['Ratio_Per_Gene'] = mix_df['Ratio_Per_Gene'].mean()
        stats_row = pd.Series(stats_row, name='Ratio_Per_Sample')
        final_df = pd.concat([mix_df, stats_row.to_frame().T])

        print_with_time(f"📈 正在生成并渲染 Excel...")
        
        # Excel 最大行限制
        MAX_EXCEL_ROWS = 1048576
        
        # 检查是否需要分多个sheet
        if len(sorted_genes) > MAX_EXCEL_ROWS - 2:  # 预留表头和统计行
            print_with_time(f"⚠️  数据集过大，将分为多个sheet")
            num_sheets = (len(sorted_genes) + MAX_EXCEL_ROWS - 3) // (MAX_EXCEL_ROWS - 2)
            print_with_time(f"   • 预计生成 {num_sheets} 个sheet")
        else:
            num_sheets = 1
        
        with pd.ExcelWriter(final_output_path, engine='openpyxl') as writer:
            # 分sheet处理
            for sheet_idx in range(num_sheets):
                # 计算当前sheet的基因范围
                start_idx = sheet_idx * (MAX_EXCEL_ROWS - 2)
                end_idx = min((sheet_idx + 1) * (MAX_EXCEL_ROWS - 2), len(sorted_genes))
                sheet_genes = sorted_genes[start_idx:end_idx]
                
                if not sheet_genes:
                    continue
                
                # 构建当前sheet的矩阵数据，根据filter_mode决定索引格式
                if filter_mode == "simple":
                    # simple模式：只使用基因名作为索引，不区分序列
                    sheet_gene_names = [g for g in sheet_genes]
                else:
                    # strict模式：使用基因名(序列标识符)作为索引，区分不同序列的相同基因
                    sheet_gene_names = [f"{g[0]}{g[1]}" for g in sheet_genes]
                sheet_matrix_data = {s: [1 if g in sample_gene_map.get(s, set()) else 0 for g in sheet_genes] for s in sorted_samples}
                sheet_df = pd.DataFrame(sheet_matrix_data, index=sheet_gene_names)
                
                # 计算统计并合并
                sheet_df['Ratio_Per_Gene'] = sheet_df.mean(axis=1)
                sheet_stats_row = sheet_df.mean(axis=0)
                sheet_stats_row.name = 'Ratio_Per_Sample'
                sheet_final_df = pd.concat([sheet_df, sheet_stats_row.to_frame().T])
                
                # 生成sheet名称
                sheet_name = f'Pangenome_{sheet_idx + 1}' if num_sheets > 1 else 'Pangenome_Matrix'
                
                # 写入当前sheet
                sheet_final_df.to_excel(writer, sheet_name=sheet_name)
                ws = writer.sheets[sheet_name]
                ws.cell(row=1, column=1).value = "Project"

                fill_red = PatternFill(start_color="FFFF8080", end_color="FFFF8080", fill_type="solid")
                fill_blue = PatternFill(start_color="FF99CCFF", end_color="FF99CCFF", fill_type="solid")
                center = Alignment(horizontal='center', vertical='center')
                border = Border(left=Side(style='thin'), right=Side(style='thin'), top=Side(style='thin'), bottom=Side(style='thin'))

                m_row, m_col = ws.max_row, ws.max_column

                # 为渲染部分添加进度条
                print_with_time(f"🎨 正在应用样式到 {sheet_name}...")
                for r in tqdm(range(1, m_row + 1), desc=f"渲染 {sheet_name}"):
                    gene_info = str(ws.cell(row=r, column=1).value).strip()
                    
                    # 蓝色行逻辑（基于矩阵 0/1 判断）
                    is_blue_row = False
                    if 1 < r < m_row and target_cols and other_cols:
                        # 获取当前基因在sheet_genes中的索引
                        gene_idx_in_sheet = r - 2  # 减去表头和第一行
                        if gene_idx_in_sheet < len(sheet_genes):
                            current_gene = sheet_genes[gene_idx_in_sheet]
                            # 获取基因在目标列和其他列中的值
                            t_vals = [1 if current_gene in sample_gene_map.get(col, set()) else 0 for col in target_cols]
                            o_vals = [1 if current_gene in sample_gene_map.get(col, set()) else 0 for col in other_cols]
                            
                            # 标蓝逻辑：
                            # -r 模式：所有目标列（标红的列）都是1，所有非目标列都是0
                            # -!r 模式：所有目标列（标红的列）都是1，所有非目标列都是0
                            # 即：无论使用 -r 还是 -!r，标蓝条件都是所有标红列都是1，所有非标红列都是0
                            is_blue = False
                            if blue_mode == "strict":
                                # 严格模式：所有列都必须满足条件
                                # 统一逻辑：所有目标列（标红的列）都是1，所有非目标列都是0
                                all_target_1 = all(v == 1 for v in t_vals)
                                all_other_0 = all(v == 0 for v in o_vals)
                                is_blue = all_target_1 and all_other_0
                            elif blue_mode == "loose":
                                # 宽松模式：大多数列满足条件即可
                                # 统一逻辑：大多数目标列（标红的列）都是1，大多数非目标列都是0
                                if t_vals and o_vals:
                                    target_1_count = sum(v == 1 for v in t_vals)
                                    other_0_count = sum(v == 0 for v in o_vals)
                                    is_blue = (target_1_count >= len(t_vals) * 0.8) and (other_0_count >= len(o_vals) * 0.8)
                            elif blue_mode == "target":
                                # 目标模式：只关注目标列，忽略非目标列的要求
                                # 统一逻辑：所有目标列（标红的列）都是1
                                is_blue = all(v == 1 for v in t_vals) if t_vals else False
                            
                            # 蓝色行逻辑
                            if is_blue:
                                if filter_mode == "simple":
                                    # 简单模式：只考虑矩阵值，不考虑基因名是否在其他组中存在
                                    is_blue_row = True
                                elif filter_mode == "strict":
                                    # 严格模式：考虑具体序列，序列不同就算不同基因
                                    # 蓝色行判断：基因在参考组中存在，在非参考组中不存在
                                    # 检查非参考组中是否有相同序列的基因
                                    has_same_sequence_in_other = False
                                    if use_r:
                                        # -r 模式：检查非参考组（other_cols）中是否有相同序列的基因
                                        for col in other_cols:
                                            if current_gene in sample_gene_map.get(col, set()):
                                                has_same_sequence_in_other = True
                                                break
                                    elif use_nr:
                                        # -!r 模式：检查非参考组（target_cols）中是否有相同序列的基因
                                        for col in target_cols:
                                            if current_gene in sample_gene_map.get(col, set()):
                                                has_same_sequence_in_other = True
                                                break
                                    is_blue_row = not has_same_sequence_in_other

                    for c in range(1, m_col + 1):
                        cell = ws.cell(row=r, column=c)
                        cell.alignment = center
                        cell.border = border

                        # 1. 标红参考名字 (第一行)
                        if r == 1 and 1 < c < m_col:
                            # 只有目标列才标红
                            if ws.cell(row=1, column=c).value in target_cols:
                                cell.fill = fill_red
                        
                        # 2. 标红基因名 (第一列)
                        if c == 1 and 1 < r < m_row:
                            # 只有在must_red_genes中的基因才标红
                            gene_idx_in_sheet = r - 2  # 减去表头和第一行
                            if gene_idx_in_sheet < len(sheet_genes):
                                current_gene = sheet_genes[gene_idx_in_sheet]
                                if current_gene in must_red_genes:
                                    cell.fill = fill_red
                        
                        # 3. 标蓝整行
                        if 1 < r < m_row and is_blue_row:
                            cell.fill = fill_blue

                        if (r == m_row and c > 1) or (c == m_col and r > 1):
                            cell.font = Font(bold=True)

                # 调整列宽
                print_with_time(f"📏 正在调整 {sheet_name} 列宽...")
                for col in tqdm(ws.columns, desc=f"调整 {sheet_name} 列宽"):
                    max_len = max([len(str(cell.value)) for cell in col if cell.value] + [12])
                    ws.column_dimensions[col[0].column_letter].width = min(max_len + 3, 50)

        print_with_time(f"\n✅ 处理完成！标红基因总数: {len(must_red_genes)}")
        print_with_time(f"📍 结果保存于: {final_output_path}")
        
        # 基因搜索功能
        if gene_search:
            print_with_time(f"\n🔍 开启基因序列搜索功能...")
            print_with_time(f"   • GFF3文件夹路径: {gene_search}")
            if matrix_path:
                print_with_time(f"   • 矩阵文件路径: {matrix_path}")
            
            # 检查GFF3路径是否存在
            if not os.path.exists(gene_search):
                print_with_time(f"❌ 错误：GFF3路径不存在: {gene_search}")
            else:
                # 提取标蓝基因
                blue_genes = []
                for gene in sorted_genes:
                    row_type = get_row_type(gene)
                    if row_type == 0:  # 蓝色行
                        # 根据 filter_mode 格式化基因名
                        if filter_mode == "simple":
                            gene_display = gene
                        else:
                            gene_name, sequence = gene
                            gene_display = f"{gene_name}({sequence})"
                        blue_genes.append((gene, gene_display))
                
                if blue_genes:
                    # 打印标蓝基因的初始统计信息
                    print_with_time(f"   • 找到 {len(blue_genes)} 个标蓝基因")
                    print_with_time(f"   • 标蓝基因列表: {', '.join([g[1] for g in blue_genes[:5]])}{'...' if len(blue_genes) > 5 else ''}")
                    
                    # 解析GFF3文件并提取序列
                    gene_annotations = {}  # 存储基因注释信息
                    gene_sequences = {}    # 存储序列信息
                    try:
                        # 从GFF3文件夹中查找与基因名对应的文件
                        gff3_files = {}
                        print_with_time(f"   • 正在GFF3文件夹中查找对应文件")
                        
                        # 遍历GFF3文件夹中的所有文件
                        for root, dirs, files in os.walk(gene_search):
                            for file in files:
                                if file.endswith('.gff3') or file.endswith('.gff'):
                                    # 提取文件名（不含扩展名）作为基因名
                                    gene_name_from_file = os.path.splitext(file)[0]
                                    gff3_files[gene_name_from_file] = os.path.join(root, file)
                        
                        print_with_time(f"   • 找到 {len(gff3_files)} 个GFF3文件")
                        
                        # 处理找到的GFF3文件
                        for gff3_file in gff3_files.values():
                            print_with_time(f"   • 处理 GFF3 文件: {os.path.basename(gff3_file)}")
                            with open(gff3_file, 'r', encoding='utf-8') as f:
                                lines = f.readlines()
                                
                                # 解析GFF3文件
                                in_sequence_section = False
                                current_sequence = ""
                                current_id = ""
                                
                                for line in lines:
                                    line = line.strip()
                                    
                                    # 检查是否进入序列部分
                                    if line == "##FASTA":
                                        in_sequence_section = True
                                        continue
                                    
                                    if not in_sequence_section:
                                        # 解析GFF3注释行
                                        if not line.startswith('#'):
                                            parts = line.split('\t')
                                            if len(parts) >= 9:
                                                seq_id = parts[0]
                                                feature_type = parts[2]
                                                start = int(parts[3])
                                                end = int(parts[4])
                                                strand = parts[6]
                                                attributes = parts[8]
                                                
                                                # 提取基因信息
                                                gene_name_attr = None
                                                locus_tag = None
                                                
                                                attr_pairs = attributes.split(';')
                                                for pair in attr_pairs:
                                                    if '=' in pair:
                                                        key, value = pair.split('=', 1)
                                                        if key == 'gene':
                                                            gene_name_attr = value
                                                        elif key == 'locus_tag':
                                                            locus_tag = value
                                                
                                                # 存储基因注释信息
                                                if gene_name_attr:
                                                    if gene_name_attr not in gene_annotations:
                                                        gene_annotations[gene_name_attr] = []
                                                    gene_annotations[gene_name_attr].append({
                                                        'seq_id': seq_id,
                                                        'start': start,
                                                        'end': end,
                                                        'strand': strand,
                                                        'locus_tag': locus_tag,
                                                        'source_file': os.path.basename(gff3_file)
                                                    })
                                    else:
                                        # 解析序列部分
                                        if line.startswith('>'):
                                            # 保存当前序列
                                            if current_id and current_sequence:
                                                # 保存原始格式的序列（保留换行）
                                                original_seq_id = f"{os.path.basename(gff3_file)}:{current_id}:original"
                                                gene_sequences[original_seq_id] = current_sequence
                                                # 同时保存去除换行的版本，用于直接索引
                                                no_newline_seq = current_sequence.replace('\n', '')
                                                gene_sequences[f"{os.path.basename(gff3_file)}:{current_id}"] = no_newline_seq
                                                # 同时保存原始ID映射，方便查找
                                                if current_id not in gene_sequences:
                                                    gene_sequences[current_id] = no_newline_seq
                                                    gene_sequences[f"{current_id}:original"] = current_sequence
                                        
                                            # 新序列开始
                                            current_id = line[1:].strip()
                                            current_sequence = ""
                                        else:
                                            # 保留原始的换行和空格
                                            current_sequence += line + '\n'
                                
                                # 保存最后一个序列
                                if current_id and current_sequence:
                                    # 保存原始格式的序列（保留换行）
                                    original_seq_id = f"{os.path.basename(gff3_file)}:{current_id}:original"
                                    gene_sequences[original_seq_id] = current_sequence
                                    # 同时保存去除换行的版本，用于直接索引
                                    no_newline_seq = current_sequence.replace('\n', '')
                                    gene_sequences[f"{os.path.basename(gff3_file)}:{current_id}"] = no_newline_seq
                                    # 同时保存原始ID映射，方便查找
                                    if current_id not in gene_sequences:
                                        gene_sequences[current_id] = no_newline_seq
                                        gene_sequences[f"{current_id}:original"] = current_sequence
                        
                        print_with_time(f"   • 解析完成，找到 {len(gene_annotations)} 个基因注释，{len(gene_sequences)} 个序列")
                        
                        # 确定序列输出路径
                        if matrix_path:
                            # 使用指定的矩阵文件路径的目录
                            sequence_output_dir = os.path.dirname(matrix_path)
                            sequence_output_path = os.path.join(sequence_output_dir, "sequence.txt")
                        else:
                            # 使用默认输出目录
                            sequence_output_path = os.path.join(out_dir, "sequence.txt")
                        
                        # 创建基因序列文本文件
                        sequence_data = []
                        
                        for gene_key, gene_display in blue_genes:
                            # 提取基因名（处理不同格式）
                            if filter_mode == "simple":
                                # simple模式：gene_display就是基因名
                                gene_name = gene_display
                            else:
                                # strict模式：gene_display格式为 "基因名(序列)"，需要提取基因名
                                # 找到第一个括号的位置
                                bracket_pos = gene_display.find('(')
                                if bracket_pos != -1:
                                    gene_name = gene_display[:bracket_pos].strip()
                                else:
                                    # 如果没有括号，使用整个字符串作为基因名
                                    gene_name = gene_display
                            
                            # 查找对应的基因注释
                            annotations = gene_annotations.get(gene_name, [])
                            sequence = "N/A"
                            start_pos = "N/A"
                            end_pos = "N/A"
                            length = "N/A"
                            
                            if annotations:
                                # 尝试所有可能的注释，直到找到匹配的序列
                                for annotation in annotations:
                                    seq_id = annotation['seq_id']
                                    start = annotation['start'] - 1  # 转换为0-based索引
                                    end = annotation['end']
                                    strand = annotation['strand']
                                    source_file = annotation.get('source_file', '')
                                    
                                    # 尝试多种序列ID查找方式
                                    possible_seq_ids = [
                                        seq_id,  # 原始序列ID
                                        f"{source_file}:{seq_id}",  # 带文件名前缀的序列ID
                                        f"{seq_id}:original",  # 原始格式序列（带换行）
                                        f"{source_file}:{seq_id}:original"  # 带文件名前缀的原始格式序列
                                    ]
                                    
                                    found_sequence = False
                                    for possible_id in possible_seq_ids:
                                        if possible_id in gene_sequences:
                                            # 优先使用原始格式的序列（带换行）进行行计算
                                            # 但实际提取时使用去除换行的版本，确保位置准确
                                            full_sequence = gene_sequences[possible_id]
                                            
                                            # 如果是原始格式（带换行），转换为无换行版本用于索引
                                            if ':original' in possible_id:
                                                no_newline_seq = full_sequence.replace('\n', '')
                                            else:
                                                no_newline_seq = full_sequence
                                            
                                            if start < len(no_newline_seq):
                                                # 提取序列
                                                # 使用指定的方法计算序列位置
                                                # 1. 找到序列的起始行和列
                                                # 假设FASTA序列每行60个字符
                                                LINE_LENGTH = 60
                                                
                                                # 计算起始位置的行号和列号（0-based）
                                                start_line = start // LINE_LENGTH
                                                start_col = start % LINE_LENGTH
                                                
                                                # 计算结束位置的行号和列号（0-based）
                                                end_line = end // LINE_LENGTH
                                                end_col = end % LINE_LENGTH
                                                
                                                # 提取序列
                                                gene_seq = ""
                                                if start_line == end_line:
                                                    # 起始和结束在同一行
                                                    gene_seq = no_newline_seq[start:end]
                                                else:
                                                    # 起始和结束在不同行
                                                    # 提取第一行的剩余部分
                                                    gene_seq += no_newline_seq[start: (start_line + 1) * LINE_LENGTH]
                                                    # 提取中间的完整行
                                                    for line in range(start_line + 1, end_line):
                                                        gene_seq += no_newline_seq[line * LINE_LENGTH: (line + 1) * LINE_LENGTH]
                                                    # 提取最后一行的开始部分
                                                    gene_seq += no_newline_seq[end_line * LINE_LENGTH: end]
                                                
                                                # 如果是负链，需要反转互补
                                                if strand == '-':
                                                    complement = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'a': 't', 't': 'a', 'c': 'g', 'g': 'c'}
                                                    gene_seq = ''.join([complement.get(base, base) for base in reversed(gene_seq)])
                                                sequence = gene_seq
                                                start_pos = str(annotation['start'])
                                                end_pos = str(annotation['end'])
                                                length = str(annotation['end'] - annotation['start'] + 1)
                                                found_sequence = True
                                                break
                                    
                                    if found_sequence:
                                        break
                            
                            sequence_data.append([gene_display, sequence, start_pos, end_pos, length])
                        
                        # 写入文本文件
                        if sequence_data:
                            with open(sequence_output_path, 'w', encoding='utf-8') as f:
                                for gene, seq, start_pos, end_pos, length in sequence_data:
                                    f.write(f"Gene: {gene}\n")
                                    f.write(f"Sequence: {seq}\n")
                                    f.write(f"Start Position: {start_pos}\n")
                                    f.write(f"End Position: {end_pos}\n")
                                    f.write(f"Length: {length}\n")
                                    f.write("-" * 80 + "\n")
                            
                            # 添加统计数据
                            with open(sequence_output_path, 'a', encoding='utf-8') as f:
                                f.write("\n" + "=" * 80 + "\n")
                                f.write("统计数据\n")
                                f.write("=" * 80 + "\n")
                                f.write(f"总标蓝基因数量: {len(sequence_data)}\n")
                                
                                # 计算成功提取序列的基因数量
                                success_count = sum(1 for item in sequence_data if item[1] != "N/A")
                                f.write(f"成功提取序列的基因数量: {success_count}\n")
                                f.write(f"提取成功率: {success_count / len(sequence_data) * 100:.2f}%\n")
                                
                                # 计算平均基因长度
                                valid_lengths = [int(item[4]) for item in sequence_data if item[4] != "N/A"]
                                if valid_lengths:
                                    avg_length = sum(valid_lengths) / len(valid_lengths)
                                    f.write(f"平均基因长度: {avg_length:.2f} bp\n")
                                    f.write(f"最长基因长度: {max(valid_lengths)} bp\n")
                                    f.write(f"最短基因长度: {min(valid_lengths)} bp\n")
                                
                                f.write("=" * 80 + "\n")
                            
                            print_with_time(f"✅ 基因序列文本文件生成完成: {sequence_output_path}")
                            print_with_time(f"   • 包含 {len(sequence_data)} 个标蓝基因的序列")
                            print_with_time(f"   • 成功提取序列的基因数量: {success_count}")
                            print_with_time(f"   • 提取成功率: {success_count / len(sequence_data) * 100:.2f}%")
                        else:
                            print_with_time(f"⚠️  未找到任何标蓝基因的序列")
                    except Exception as e:
                        print_with_time(f"❌ 基因序列搜索失败：{str(e)}")
                else:
                    print_with_time(f"⚠️  未找到标蓝基因，跳过序列搜索")
        
        # 关机功能
        if shutdown:
            print_with_time(f"\n⏰ 任务已完成，将在10秒后关机...")
            import time
            time.sleep(10)
            os.system("shutdown /s /t 0")
            
    except Exception as e:
        print_with_time(f"❌ 发生错误：{str(e)}")
        print_with_time(f"🔍 错误类型：{type(e).__name__}")
        import traceback
        traceback.print_exc()
        return

if __name__ == "__main__":
    import sys
    
    # 首先检查是否有 --clear-log 参数
    if "--clear-log" in sys.argv:
        import shutil
        log_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "log")
        if os.path.exists(log_dir):
            # 删除目录中的所有文件
            for file in os.listdir(log_dir):
                file_path = os.path.join(log_dir, file)
                if os.path.isfile(file_path):
                    os.remove(file_path)
            print(f"✅ 所有日志文件已清空: {log_dir}")
        else:
            print(f"⚠️  日志目录不存在: {log_dir}")
        exit(0)
    
    # 正常的参数解析
    parser = argparse.ArgumentParser(description="Pangenome分析工具，支持基因存在/缺失矩阵生成、样本标红、蓝色行筛选等功能",
                                     formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument("-i", "--input", help="输入路径（目录或文件）\n示例：-i data/ 或 -i data/pangenome.csv\n说明：指定包含CSV文件的目录或单个CSV文件路径\n注意：CSV文件应包含基因存在/缺失数据，格式为基因名在前，样本数据在后")
    parser.add_argument("-o", "--output", default="pangenome_mix.xlsx", help="输出文件名，默认值为 pangenome_mix.xlsx\n示例：-o result.xlsx\n说明：指定生成的Excel矩阵文件名称\n注意：文件会自动添加.xlsx后缀（如果没有）")
    parser.add_argument("-r", "--ref", nargs='+', help="正向参考组（标红匹配的样本和基因）\n可以是多个.fna文件或目录\n示例：-r sample1.fna sample2.fna 或 -r samples/\n说明：指定参考样本，匹配的样本和基因会被标红\n注意：参考样本应包含完整的基因序列信息")
    parser.add_argument("-!r", dest="not_ref", nargs='+', help="反向参考组（标红未匹配的样本和基因，与 -r 互补）\n可以是多个.fna文件或目录\n示例：-!r sample1.fna（则其他样本会被标红）\n说明：指定非参考样本，未匹配的样本和基因会被标红\n注意：与-r参数互斥使用")
    parser.add_argument("--keep", nargs='+', help="仅保留指定颜色的基因块，可选值: blue, red, white，支持空格或逗号分隔\n示例：--keep blue,red 或 --keep blue red\n说明：过滤基因块，只保留指定颜色的行\n注意：颜色值必须是blue、red或white之一")
    parser.add_argument("-m", "--filter-mode", choices=["simple", "strict"], default="simple", help="筛选模式:\n  simple: 只考虑基因名字，不管序列是否不同（默认）\n  strict: 考虑具体序列，序列不同就算不同基因\n示例：-m strict\n说明：控制基因唯一性判断方式\n注意：strict模式会更准确但处理速度较慢")
    parser.add_argument("--blue-mode", choices=["strict", "loose", "target"], default="strict", help="蓝色行判断模式:\n  strict: 所有列都必须满足条件（默认）\n  loose: 大多数列满足条件即可\n  target: 只关注目标列，忽略非目标列的要求\n示例：--blue-mode loose\n说明：控制如何判断哪些行为蓝色行\n注意：不同模式会影响蓝色行的数量")
    parser.add_argument("--all", action="store_true", help="生成两种模式的文件：simple和strict\n说明：同时生成两种筛选模式的Excel文件\n注意：会生成两个文件，分别对应simple和strict模式")
    parser.add_argument("--shutdown", action="store_true", help="处理完成后自动关机\n示例：--shutdown\n说明：任务完成后系统自动关机\n注意：仅在所有处理完成后执行关机操作")
    parser.add_argument("--no-confirm", action="store_true", help="跳过用户确认，直接生成Excel文件\n示例：--no-confirm\n说明：无需用户输入，直接开始处理\n注意：使用此参数会自动覆盖已存在的输出文件")
    parser.add_argument("--gene-search", nargs='+', help="开启基因序列搜索功能，需要指定GFF3文件夹路径和矩阵文件路径\n格式：--gene-search gff3_dir matrix.xlsx\n示例：--gene-search gff3/ result.xlsx\n说明：从GFF3文件中提取标蓝基因的序列信息\n注意：需要同时指定GFF3文件夹和矩阵文件路径")
    parser.add_argument("--clear-log", action="store_true", help="清空所有日志文件\n示例：--clear-log\n说明：删除log目录下的所有日志文件\n注意：此操作不可恢复，请谨慎使用")
    args = parser.parse_args()
    
    # 处理--keep参数，支持空格或逗号分隔
    keep = None
    if args.keep:
        keep = []
        for item in args.keep:
            # 分割逗号分隔的值
            colors = [c.strip() for c in item.split(',')]
            keep.extend(colors)
        
        # 验证颜色值
        valid_colors = ["blue", "red", "white"]
        for color in keep:
            if color not in valid_colors:
                print(f"❌ 错误：无效的颜色值 '{color}'，可选值: blue, red, white")
                exit(1)
    
    # 验证参数：要么提供 -i，要么提供 --gene-search
    if not args.input and not args.gene_search:
        print(f"❌ 错误：必须提供 -i/--input 或 --gene-search 参数")
        parser.print_help()
        exit(1)
    
    # 处理--gene-search参数，现在它是一个列表
    gene_search = None
    matrix_path = None
    if args.gene_search:
        # 第一个参数是GFF3文件夹路径
        gene_search = args.gene_search[0]
        # 第二个参数是矩阵文件路径
        if len(args.gene_search) > 1:
            matrix_path = args.gene_search[1]
    
    try:
        # 如果只提供了 --gene-search 参数，直接执行基因搜索
        if args.gene_search and not args.input:
            print_with_time(f"🔍 直接执行基因序列搜索功能...")
            print_with_time(f"   • GFF3文件夹路径: {gene_search}")
            if matrix_path:
                print_with_time(f"   • 矩阵文件路径: {matrix_path}")
            
            # 检查GFF3文件夹是否存在
            if not os.path.exists(gene_search):
                print_with_time(f"❌ 错误：GFF3文件夹不存在: {gene_search}")
            else:
                # 检查矩阵文件是否存在
                if not matrix_path:
                    print_with_time(f"❌ 错误：必须指定矩阵文件路径（格式：gff3_dir matrix_path）")
                elif not os.path.exists(matrix_path):
                    print_with_time(f"❌ 错误：矩阵文件不存在: {matrix_path}")
                else:
                    print_with_time(f"📖 正在读取矩阵文件: {matrix_path}")
                    
                    # 从矩阵文件中读取标蓝基因
                    blue_genes = []
                    try:
                        import openpyxl
                        wb = openpyxl.load_workbook(matrix_path)
                        ws = wb.active
                        
                        # 遍历所有行，跳过表头
                        for row in ws.iter_rows(min_row=2):
                            gene_cell = row[0]
                            if gene_cell.value:
                                gene_display = gene_cell.value
                                # 检查是否为标蓝行（通过单元格填充颜色判断）
                                if gene_cell.fill.start_color.rgb == "FF99CCFF":  # 蓝色填充
                                    blue_genes.append((gene_display, gene_display))
                        
                        wb.close()
                        
                        print_with_time(f"   • 找到 {len(blue_genes)} 个标蓝基因")
                        if blue_genes:
                            print_with_time(f"   • 标蓝基因列表: {', '.join([g[1] for g in blue_genes[:5]])}{'...' if len(blue_genes) > 5 else ''}")
                            
                            # 解析GFF3文件并提取序列
                            gene_annotations = {}  # 存储基因注释信息
                            gene_sequences = {}    # 存储序列信息
                            
                            # 从GFF3文件夹中查找与基因名对应的文件
                            gff3_files = {}
                            print_with_time(f"   • 正在GFF3文件夹中查找对应文件")
                            
                            # 遍历GFF3文件夹中的所有文件
                            for root, dirs, files in os.walk(gene_search):
                                for file in files:
                                    if file.endswith('.gff3') or file.endswith('.gff'):
                                        # 提取文件名（不含扩展名）作为基因名
                                        gene_name_from_file = os.path.splitext(file)[0]
                                        gff3_files[gene_name_from_file] = os.path.join(root, file)
                            
                            print_with_time(f"   • 找到 {len(gff3_files)} 个GFF3文件")
                            
                            # 处理找到的GFF3文件
                            for gff3_file in gff3_files.values():
                                print_with_time(f"   • 处理 GFF3 文件: {os.path.basename(gff3_file)}")
                                with open(gff3_file, 'r', encoding='utf-8') as f:
                                        lines = f.readlines()
                                        
                                        # 解析GFF3文件
                                        in_sequence_section = False
                                        current_sequence = ""
                                        current_id = ""
                                        
                                        for line in lines:
                                            line = line.strip()
                                            
                                            # 检查是否进入序列部分
                                            if line == "##FASTA":
                                                in_sequence_section = True
                                                continue
                                            
                                            if not in_sequence_section:
                                                # 解析GFF3注释行
                                                if not line.startswith('#'):
                                                    parts = line.split('\t')
                                                    if len(parts) >= 9:
                                                        seq_id = parts[0]
                                                        feature_type = parts[2]
                                                        start = int(parts[3])
                                                        end = int(parts[4])
                                                        strand = parts[6]
                                                        attributes = parts[8]
                                                        
                                                        # 提取基因信息
                                                        gene_name_attr = None
                                                        locus_tag = None
                                                        
                                                        attr_pairs = attributes.split(';')
                                                        for pair in attr_pairs:
                                                            if '=' in pair:
                                                                key, value = pair.split('=', 1)
                                                                if key == 'gene':
                                                                    gene_name_attr = value
                                                                elif key == 'locus_tag':
                                                                    locus_tag = value
                                                        
                                                        # 存储基因注释信息
                                                        if gene_name_attr:
                                                            if gene_name_attr not in gene_annotations:
                                                                gene_annotations[gene_name_attr] = []
                                                            gene_annotations[gene_name_attr].append({
                                                                'seq_id': seq_id,
                                                                'start': start,
                                                                'end': end,
                                                                'strand': strand,
                                                                'locus_tag': locus_tag,
                                                                'source_file': os.path.basename(gff3_file)
                                                            })
                                            else:
                                                # 解析序列部分
                                                if line.startswith('>'):
                                                    # 保存当前序列
                                                    if current_id and current_sequence:
                                                        # 保存原始格式的序列（保留换行）
                                                        original_seq_id = f"{os.path.basename(gff3_file)}:{current_id}:original"
                                                        gene_sequences[original_seq_id] = current_sequence
                                                        # 同时保存去除换行的版本，用于直接索引
                                                        no_newline_seq = current_sequence.replace('\n', '')
                                                        gene_sequences[f"{os.path.basename(gff3_file)}:{current_id}"] = no_newline_seq
                                                        # 同时保存原始ID映射，方便查找
                                                        if current_id not in gene_sequences:
                                                            gene_sequences[current_id] = no_newline_seq
                                                            gene_sequences[f"{current_id}:original"] = current_sequence
                                                
                                                    # 新序列开始
                                                    current_id = line[1:].strip()
                                                    current_sequence = ""
                                                else:
                                                    # 保留原始的换行和空格
                                                    current_sequence += line + '\n'
                                        
                                        # 保存最后一个序列
                                        if current_id and current_sequence:
                                            # 保存原始格式的序列（保留换行）
                                            original_seq_id = f"{os.path.basename(gff3_file)}:{current_id}:original"
                                            gene_sequences[original_seq_id] = current_sequence
                                            # 同时保存去除换行的版本，用于直接索引
                                            no_newline_seq = current_sequence.replace('\n', '')
                                            gene_sequences[f"{os.path.basename(gff3_file)}:{current_id}"] = no_newline_seq
                                            # 同时保存原始ID映射，方便查找
                                            if current_id not in gene_sequences:
                                                gene_sequences[current_id] = no_newline_seq
                                                gene_sequences[f"{current_id}:original"] = current_sequence

                                print_with_time(f"   • 解析完成，找到 {len(gene_annotations)} 个基因注释，{len(gene_sequences)} 个序列")
                                
                                # 确定序列输出路径
                                if matrix_path:
                                    # 使用指定的矩阵文件路径的目录
                                    sequence_output_dir = os.path.dirname(matrix_path)
                                    sequence_output_path = os.path.join(sequence_output_dir, "sequence.txt")
                                else:
                                    # 使用默认输出目录
                                    sequence_output_path = os.path.join(os.getcwd(), "sequence.txt")
                                
                                # 创建基因序列文本文件
                                sequence_data = []
                                
                                for gene, gene_display in blue_genes:
                                    # 提取基因名
                                    gene_name = gene_display
                                    
                                    # 查找对应的基因注释
                                    annotations = gene_annotations.get(gene_name, [])
                                    sequence = "N/A"
                                    start_pos = "N/A"
                                    end_pos = "N/A"
                                    length = "N/A"
                                    
                                    if annotations:
                                        # 尝试所有可能的注释，直到找到匹配的序列
                                        for annotation in annotations:
                                            seq_id = annotation['seq_id']
                                            start = annotation['start'] - 1  # 转换为0-based索引
                                            end = annotation['end']
                                            strand = annotation['strand']
                                            source_file = annotation.get('source_file', '')
                                            
                                            # 尝试多种序列ID查找方式
                                            possible_seq_ids = [
                                                seq_id,  # 原始序列ID
                                                f"{source_file}:{seq_id}",  # 带文件名前缀的序列ID
                                                f"{seq_id}:original",  # 原始格式序列（带换行）
                                                f"{source_file}:{seq_id}:original"  # 带文件名前缀的原始格式序列
                                            ]
                                            
                                            found_sequence = False
                                            for possible_id in possible_seq_ids:
                                                if possible_id in gene_sequences:
                                                    # 优先使用原始格式的序列（带换行）进行行计算
                                                    # 但实际提取时使用去除换行的版本，确保位置准确
                                                    full_sequence = gene_sequences[possible_id]
                                                    
                                                    # 如果是原始格式（带换行），转换为无换行版本用于索引
                                                    if ':original' in possible_id:
                                                        no_newline_seq = full_sequence.replace('\n', '')
                                                    else:
                                                        no_newline_seq = full_sequence
                                                    
                                                    if start < len(no_newline_seq):
                                                        # 提取序列
                                                        # 使用指定的方法计算序列位置
                                                        # 1. 找到序列的起始行和列
                                                        # 假设FASTA序列每行60个字符
                                                        LINE_LENGTH = 60
                                                        
                                                        # 计算起始位置的行号和列号（0-based）
                                                        start_line = start // LINE_LENGTH
                                                        start_col = start % LINE_LENGTH
                                                        
                                                        # 计算结束位置的行
                                                        end_line = end // LINE_LENGTH
                                                        end_col = end % LINE_LENGTH
                                                        
                                                        # 提取实际序列
                                                        sequence = no_newline_seq[start:end]
                                                        start_pos = start + 1  # 转换回1-based位置
                                                        end_pos = end
                                                        length = end - start
                                                        
                                                        # 处理负链
                                                        if strand == '-':
                                                            # 反向互补
                                                            complement = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'a': 't', 't': 'a', 'c': 'g', 'g': 'c'}
                                                            sequence = ''.join(complement.get(base, base) for base in reversed(sequence))
                                                        
                                                        found_sequence = True
                                                        break
                                            
                                            if found_sequence:
                                                break
                                    
                                    sequence_data.append({
                                        'gene': gene_name,
                                        'sequence': sequence,
                                        'start': start_pos,
                                        'end': end_pos,
                                        'length': length
                                    })
                                    
                                    print_with_time(f"   • 处理基因: {gene_name}, 序列长度: {length}")
                                
                                # 写入序列文件
                                with open(sequence_output_path, 'w', encoding='utf-8') as f:
                                    for item in sequence_data:
                                        f.write(f">{item['gene']} (start:{item['start']}, end:{item['end']}, length:{item['length']})\n")
                                        f.write(f"{item['sequence']}\n\n")
                                
                            print_with_time(f"✅ 基因序列提取完成！")
                            print_with_time(f"   • 输出文件: {sequence_output_path}")
                            print_with_time(f"   • 处理基因数: {len(sequence_data)}")
                    except Exception as e:
                        print_with_time(f"❌ 读取矩阵文件失败: {str(e)}")
                        import traceback
                        traceback.print_exc()
                        exit(0)
        else:
            # 正常处理pangenome数据
            # 处理输入路径
            input_path = args.input
            if not input_path:
                print_with_time("❌ 错误：必须提供输入路径")
                exit(1)
            
            # 处理输出文件名
            output_filename = args.output
            if not output_filename.endswith('.xlsx'):
                output_filename += '.xlsx'
            
            # 处理参考样本
            ref_paths = args.ref
            not_ref_paths = args.not_ref
            
            # 处理筛选模式
            filter_mode = args.filter_mode
            
            # 处理蓝色行判断模式
            blue_mode = args.blue_mode
            
            # 处理--all参数
            generate_all = args.all
            
            # 处理--shutdown参数
            shutdown = args.shutdown
            
            # 处理--no-confirm参数
            no_confirm = args.no_confirm
            
            # 处理基因序列搜索
            gene_search = args.gene_search
            
            # 执行主处理函数
            process_pangenome(input_path, output_filename, ref_paths, not_ref_paths, filter_mode, blue_mode, generate_all, shutdown, no_confirm, keep)
    except Exception as e:
        print_with_time(f"❌ 程序执行失败: {str(e)}")
        import traceback
        traceback.print_exc()
        exit(1)