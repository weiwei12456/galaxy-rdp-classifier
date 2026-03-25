import sys
import argparse
import re

# RDP Fixed Rank Structure (Depth 0 to 6)
RANK_NAMES = ['root', 'domain', 'phylum', 'class', 'order', 'family', 'genus']

class Node:
    def __init__(self, name, rank_idx, parent_id, node_id):
        self.name = name
        self.rank_idx = rank_idx
        self.parent_id = parent_id
        self.id = node_id

class RDPBuilder:
    def __init__(self):
        self.nodes = []
        self.path_to_id = {}
        # Init Root
        self.root_node = Node("Root", 0, -1, 0)
        self.nodes.append(self.root_node)
        self.path_to_id["Root"] = 0
        self.current_max_id = 0
        self.seq_map = {} # ID -> Full Lineage String

    def clean_name(self, name, mode):
        """Cleans rank names based on DB type"""
        name = name.strip()
        # Remove quotes
        name = name.replace('"', '').replace("'", "")
        # Remove version numbers often found in SILVA like (100)
        name = re.sub(r'\(\d+\)', '', name)
        
        if mode == 'greengenes':
            # Remove k__, p__ prefixes
            name = re.sub(r'^[kpcofgs]__', '', name)
        elif mode == 'silva':
            # Remove D_0__ style prefixes if present
            name = re.sub(r'^[D-d]_\d+__', '', name)
            
        # Replace spaces with underscores
        name = name.replace(' ', '_')
        if not name or name == "uncultured": 
            return "Unclassified"
        return name

    def add_lineage(self, seq_id, raw_lineage_str, mode):
        """Parses a lineage string, adds to tree, and stores mapping"""
        # Split by semicolon
        parts = [p for p in re.split(r'[;]', raw_lineage_str) if p.strip()]
        
        current_path_str = "Root"
        parent_id = 0
        cleaned_parts = []

        for i, part in enumerate(parts):
            depth = i + 1
            if depth >= len(RANK_NAMES): break # Limit to Genus
            
            clean_part = self.clean_name(part, mode)
            cleaned_parts.append(clean_part)
            
            current_path_str += ";" + clean_part
            
            # Add to Tree if new
            if current_path_str not in self.path_to_id:
                self.current_max_id += 1
                new_node = Node(clean_part, depth, parent_id, self.current_max_id)
                self.nodes.append(new_node)
                self.path_to_id[current_path_str] = self.current_max_id
                parent_id = self.current_max_id
            else:
                parent_id = self.path_to_id[current_path_str]
        
        # Save the full lineage for the Fasta header
        if cleaned_parts:
            self.seq_map[seq_id] = "Root;" + ";".join(cleaned_parts)

    def write_tree(self, filepath):
        with open(filepath, 'w') as f:
            for node in self.nodes:
                rank_name = RANK_NAMES[node.rank_idx] if node.rank_idx < len(RANK_NAMES) else "unknown"
                f.write(f"{node.id}*{node.name}*{node.parent_id}*{node.rank_idx}*{rank_name}\n")

    def process_fasta_output(self, input_fasta, output_fasta):
        count = 0
        with open(input_fasta, 'r') as f_in, open(output_fasta, 'w') as f_out:
            header = None
            seq_lines = []
            
            def write_entry(h, s_lines):
                nonlocal count
                if not h: return
                # Extract clean ID (first word after >)
                sid = h.strip().split()[0].replace('>', '')
                
                if sid in self.seq_map:
                    lineage = self.seq_map[sid]
                    f_out.write(f">{sid} {lineage}\n")
                    f_out.write("".join(s_lines) + "\n")
                    count += 1
            
            for line in f_in:
                if line.startswith(">"):
                    if header: write_entry(header, seq_lines)
                    header = line
                    seq_lines = []
                else:
                    seq_lines.append(line.strip())
            write_entry(header, seq_lines)
        return count

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--mode', choices=['silva', 'greengenes'], required=True)
    parser.add_argument('--fasta', required=True, help="Input Fasta path")
    parser.add_argument('--taxonomy', help="Input Taxonomy path (only for GreenGenes)")
    parser.add_argument('--out_fasta', required=True)
    parser.add_argument('--out_tax', required=True)
    args = parser.parse_args()

    builder = RDPBuilder()
    print(f"Mode: {args.mode}")

    # --- LOGIC BRANCH ---
    
    # CASE 1: SILVA (Single File Parsing)
    if args.mode == 'silva':
        print(f"Processing SILVA Fasta: {args.fasta}")
        # We need to read the fasta TWICE. 
        # Pass 1: Build Tree from headers. Pass 2: Write Output.
        # This avoids loading huge fasta into RAM.
        
        with open(args.fasta, 'r') as f:
            for line in f:
                if line.startswith(">"):
                    # Header: >AB001 Bacteria;Proteobacteria;...
                    content = line.strip().replace('>', '', 1)
                    parts = content.split(None, 1) # Split ID and the rest
                    
                    if len(parts) < 2: continue # No taxonomy found
                    
                    seq_id = parts[0]
                    tax_str = parts[1]
                    builder.add_lineage(seq_id, tax_str, 'silva')

    # CASE 2: GREENGENES (Two File Parsing)
    elif args.mode == 'greengenes':
        if not args.taxonomy:
            print("Error: Taxonomy file required for GreenGenes mode")
            sys.exit(1)
            
        print(f"Processing GreenGenes Taxonomy: {args.taxonomy}")
        with open(args.taxonomy, 'r') as f:
            for line in f:
                if line.startswith("#") or not line.strip(): continue
                parts = line.strip().split('\t')
                if len(parts) < 2: continue
                
                seq_id = parts[0]
                tax_str = parts[1]
                builder.add_lineage(seq_id, tax_str, 'greengenes')

    # --- COMMON OUTPUT ---
    print(f"Building Tree File: {args.out_tax}")
    builder.write_tree(args.out_tax)
    
    print(f"Rewriting Fasta File: {args.out_fasta}")
    processed_count = builder.process_fasta_output(args.fasta, args.out_fasta)
    
    print(f"Done. Processed {processed_count} sequences.")

if __name__ == "__main__":
    main()