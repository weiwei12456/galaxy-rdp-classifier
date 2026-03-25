#!/usr/bin/env python
"""
Galaxy wrapper for RDP Classifier training (Fixed for SILVA 138.2).
Handles SILVA duplicate taxon names and ensures UNIFORM taxonomic depth.
"""

import argparse
import os
import subprocess
import sys
import tarfile
import tempfile
from collections import defaultdict

# RDP Classifier 训练通常要求的标准深度 (Domain -> Genus)
# 0:root, 1:domain, 2:phylum, 3:class, 4:order, 5:family, 6:genus
TARGET_DEPTH = 6 

def parse_args():
    parser = argparse.ArgumentParser(description="Train RDP Classifier")
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--taxonomy", required=True)
    parser.add_argument("--output", required=True)
    return parser.parse_args()


def build_tree(tax_path):
    """Parse taxonomy tree. Format: taxid*name*parent_taxid*depth*rank"""
    nodes = {}
    with open(tax_path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split("*")
            if len(parts) != 5:
                continue
            taxid = int(parts[0])
            nodes[taxid] = {
                "name": parts[1],
                "orig_name": parts[1],
                "parent_id": int(parts[2]),
                "depth": int(parts[3]),
                "rank": parts[4],
            }
    return nodes


def deduplicate_names(nodes):
    """Rename duplicate taxon names to be globally unique."""
    name_to_ids = defaultdict(list)
    for taxid, node in nodes.items():
        name_to_ids[node["name"]].append(taxid)

    rename_count = 0
    for name, taxids in list(name_to_ids.items()):
        if len(taxids) <= 1:
            continue
        for taxid in taxids:
            pid = nodes[taxid]["parent_id"]
            if pid in nodes:
                pname = nodes[pid]["orig_name"]
                nodes[taxid]["name"] = "{}_{}".format(name, pname)
            else:
                nodes[taxid]["name"] = "{}_{}".format(name, taxid)
            rename_count += 1

    # Iteratively resolve remaining duplicates
    for _ in range(10):
        name_check = defaultdict(list)
        for taxid, node in nodes.items():
            name_check[node["name"]].append(taxid)
        still_dup = False
        for nm, tids in name_check.items():
            if len(tids) <= 1:
                continue
            still_dup = True
            for tid in tids[1:]:
                nodes[tid]["name"] = "{}_{}".format(nm, tid)
                rename_count += 1
        if not still_dup:
            break

    return rename_count


def pad_taxonomy_tree(nodes):
    """
    【关键修复】
    遍历分类树，如果某个分支是叶子节点但深度小于 TARGET_DEPTH，
    则自动添加 '_unclassified' 子节点直到达到目标深度。
    """
    print(f"  Verifying tree depth (Target: {TARGET_DEPTH})...")
    
    # 获取当前最大的 taxid，以便添加新节点
    max_id = max(nodes.keys()) if nodes else 0
    next_id = max_id + 1
    added_count = 0

    # 预定义 RDP 常见的 rank 名称用于补齐
    ranks = ["root", "domain", "phylum", "class", "order", "family", "genus", "species"]

    # 循环检查直到所有叶子节点都达到目标深度
    while True:
        # 1. 找出当前所有的父节点 ID
        parent_ids = set()
        for n in nodes.values():
            parent_ids.add(n["parent_id"])

        modifications = {}
        
        # 2. 遍历所有节点
        for taxid, node in nodes.items():
            # 如果该节点没有出现在 parent_ids 中，说明它是叶子节点
            if taxid not in parent_ids:
                current_depth = node["depth"]
                
                # 如果深度不足，需要补齐
                if current_depth < TARGET_DEPTH:
                    # 创建新子节点
                    new_name = "{}_unclassified".format(node["name"])
                    new_depth = current_depth + 1
                    
                    # 尝试猜测 rank 名称
                    new_rank = ranks[new_depth] if new_depth < len(ranks) else "no_rank"

                    modifications[next_id] = {
                        "name": new_name,
                        "orig_name": new_name, # 补齐的节点 orig_name 设为相同，不影响解析
                        "parent_id": taxid,
                        "depth": new_depth,
                        "rank": new_rank
                    }
                    next_id += 1

        if not modifications:
            break
        
        # 应用更新
        nodes.update(modifications)
        added_count += len(modifications)

    return added_count


def build_children_by_orig_name(nodes):
    """Build lookup: parent_taxid -> {orig_name: taxid} for tree walking."""
    children = defaultdict(dict)
    for taxid, node in nodes.items():
        pid = node["parent_id"]
        orig = node["orig_name"]
        if orig not in children[pid]:
            children[pid] = children.get(pid, {})
            children[pid][orig] = taxid
    return children


def resolve_lineage(lineage_parts, nodes, children_lookup, root_id=0):
    """
    Walk tree to resolve a FASTA lineage.
    Because we padded the tree, we can now safely traverse deeper.
    """
    new_names = []
    current_id = root_id

    for i, part in enumerate(lineage_parts):
        # 处理 Root
        if i == 0:
            if current_id in nodes:
                if nodes[current_id]["orig_name"] == part:
                    new_names.append(nodes[current_id]["name"])
                    continue
                else:
                    found = False
                    for tid, n in nodes.items():
                        if n["orig_name"] == part and n["depth"] == 0:
                            current_id = tid
                            new_names.append(n["name"])
                            found = True
                            break
                    if not found:
                        return None
            continue

        # 查找子节点
        kids = children_lookup.get(current_id, {})
        
        # 尝试匹配
        if part in kids:
            child_id = kids[part]
            new_names.append(nodes[child_id]["name"])
            current_id = child_id
        else:
            # 如果匹配不到，可能是原数据里有一些额外的层级
            # 但既然我们已经补齐了树，这里如果断了，就尝试找 "Unclassified" 的路径
            # 或者直接停止，保留原始名称（但这会导致 RDP 报错）
            
            # 策略：如果找不到精确匹配，但存在以当前节点命名的 _unclassified 子节点，走那条路
            unclass_name = "{}_unclassified".format(nodes[current_id]["name"])
            # 注意：这里需要去 children_lookup 里找 orig_name 是 unclass_name 的
            # 但我们在 pad_taxonomy_tree 里设置了 orig_name = name
            
            if unclass_name in kids:
                child_id = kids[unclass_name]
                new_names.append(nodes[child_id]["name"])
                current_id = child_id
            else:
                # 实在找不到，只能截断或者保留（保留会导致 Crash）
                # 简单的处理是：停止解析
                break
    
    # 【最后一道防线】
    # 此时 new_names 可能长度不足 TARGET_DEPTH (比如原始序列就短，或者解析中断)
    # 我们继续沿着 _unclassified 往下走，直到达到 TARGET_DEPTH
    while len(new_names) < TARGET_DEPTH:
        kids = children_lookup.get(current_id, {})
        current_name = nodes[current_id]["name"]
        unclass_name = "{}_unclassified".format(current_name)
        
        # 在子节点中找补齐节点
        # 注意：pad_taxonomy_tree 保证了如果深度不够一定有子节点
        found_pad = False
        for k_orig, k_tid in kids.items():
            if nodes[k_tid]["name"] == unclass_name:
                new_names.append(unclass_name)
                current_id = k_tid
                found_pad = True
                break
        
        if not found_pad:
            # 理论上不应该到这里，除非 tree padding 逻辑有漏
            break

    # 确保输出不超过目标深度
    return new_names[:TARGET_DEPTH]


def fix_fasta(fasta_in, fasta_out, nodes, children_lookup):
    """Rewrite FASTA headers."""
    root_id = 0
    for tid, n in nodes.items():
        if n["depth"] == 0:
            root_id = tid
            break

    updated = 0
    failed = 0
    total = 0

    with open(fasta_in) as fin, open(fasta_out, "w") as fout:
        for line in fin:
            if not line.startswith(">"):
                fout.write(line)
                continue

            total += 1
            parts = line.strip().split(None, 1)
            if len(parts) < 2:
                fout.write(line)
                continue

            seq_id = parts[0]
            lineage_str = parts[1]
            lineage_parts = lineage_str.split(";")

            # 解析并补齐
            new_names = resolve_lineage(lineage_parts, nodes, children_lookup, root_id)

            if new_names:
                # 强制检查：必须是 TARGET_DEPTH
                if len(new_names) == TARGET_DEPTH:
                    fout.write("{} {}\n".format(seq_id, ";".join(new_names)))
                    updated += 1
                else:
                    # 依然不足？跳过该序列，避免 RDP 报错
                    # print(f"Skipping {seq_id}: depth {len(new_names)}")
                    failed += 1
            else:
                failed += 1

    print("  Updated: {}/{} headers".format(updated, total))
    if failed > 0:
        print("  Skipped: {} headers (depth mismatch or resolve fail)".format(failed))


def write_taxonomy(nodes, path):
    """Write taxonomy tree file."""
    with open(path, "w") as f:
        for tid in sorted(nodes.keys()):
            n = nodes[tid]
            f.write("{}*{}*{}*{}*{}\n".format(
                tid, n["name"], n["parent_id"], n["depth"], n["rank"]))


def run_training(fasta_path, taxonomy_path, output_path):
    """Main pipeline."""
    with tempfile.TemporaryDirectory() as tmp:
        train_dir = os.path.join(tmp, "model")
        os.makedirs(train_dir)
        fixed_tax = os.path.join(tmp, "tax.txt")
        fixed_fasta = os.path.join(tmp, "seq.fasta")

        print("Step 1: Loading taxonomy...")
        sys.stdout.flush()
        nodes = build_tree(taxonomy_path)
        print("  {} nodes loaded".format(len(nodes)))

        print("Step 2: Deduplicating names...")
        sys.stdout.flush()
        n_renamed = deduplicate_names(nodes)
        print("  Renamed {} nodes".format(n_renamed))

        print("Step 3: Padding taxonomy tree...")
        sys.stdout.flush()
        n_padded = pad_taxonomy_tree(nodes)
        print("  Added {} padding nodes (to ensure depth {})".format(n_padded, TARGET_DEPTH))

        # Write the FIXED taxonomy (including padding)
        write_taxonomy(nodes, fixed_tax)

        print("Step 4: Building tree index...")
        sys.stdout.flush()
        children_lookup = build_children_by_orig_name(nodes)
        print("  Index built")

        print("Step 5: Fixing FASTA headers...")
        sys.stdout.flush()
        fix_fasta(fasta_path, fixed_fasta, nodes, children_lookup)

        print("Step 6: Training RDP Classifier...")
        sys.stdout.flush()
        # Ensure memory is sufficient for Java
        cmd = ["rdp_classifier", "train", "-o", train_dir,
               "-s", fixed_fasta, "-t", fixed_tax]
        
        # Optional: Add Java memory options if needed via wrapper env var
        # e.g. _JAVA_OPTIONS="-Xmx16g"
        
        print("  {}".format(" ".join(cmd)))
        sys.stdout.flush()

        try:
            result = subprocess.run(cmd, capture_output=True, text=True, check=False)
        except FileNotFoundError:
            sys.exit("Error: rdp_classifier not found")

        if result.stdout:
            print(result.stdout)
        if result.stderr:
            print(result.stderr, file=sys.stderr)
        if result.returncode != 0:
            sys.exit("Training failed (exit {})".format(result.returncode))

        # Check .properties
        props = None
        for r, d, files in os.walk(train_dir):
            for f in files:
                if f.endswith(".properties"):
                    props = os.path.join(r, f)
                    break
        if not props:
            sys.exit("Error: No .properties file produced")

        print("\nOutput files:")
        for f in sorted(os.listdir(train_dir)):
            sz = os.path.getsize(os.path.join(train_dir, f))
            print("  {} ({:,} bytes)".format(f, sz))

        print("\nStep 7: Packaging...")
        with tarfile.open(output_path, "w:gz") as tar:
            for f in os.listdir(train_dir):
                tar.add(os.path.join(train_dir, f), arcname=f)

        print("Archive: {:,} bytes".format(os.path.getsize(output_path)))
        print("Done!")


if __name__ == "__main__":
    args = parse_args()
    run_training(args.fasta, args.taxonomy, args.output)