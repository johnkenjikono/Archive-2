import sys
import re
from Bio.SeqIO.FastaIO import SimpleFastaParser

try:
    from steps.reroot_tree import _resolve_outgroup_name
except ImportError:  # run as a script: python steps/move_largest_numeric.py
    from reroot_tree import _resolve_outgroup_name

def get_numeric_value(text):
    """
    Extracts all digits from a string and converts them to a single integer.
    Example: 'GCA_001687385.1_ASM168738v1_genomic' becomes 168738511687381
    """
    digits = re.sub(r'\D', '', text)
    if not digits:
        return -1
    return int(digits)


def move_largest_numeric_to_top(input_fasta, output_fasta, target_id=None):
    print(f"Reading {input_fasta}...")
    
    # (id, title, seq) tuples; avoids SeqRecord overhead on large core alignments.
    with open(input_fasta) as handle:
        records = [(title.split(None, 1)[0], title, seq) for title, seq in SimpleFastaParser(handle)]
    if not records:
        print("❌ No sequences found in the file!")
        return False
    
    # CRITICAL: Validate alignment (all sequences must be same length for tree building)
    lengths = set(len(seq) for _, _, seq in records)
    if len(lengths) > 1:
        print(f"⚠️  WARNING: Sequences have different lengths: {sorted(lengths)}")
        print(f"    This will cause FastTree to CRASH!")
        print(f"    Please inspect the Panaroo core-gene alignment before proceeding")
        return False
    
    seq_len = list(lengths)[0]
    print(f"✅ All sequences aligned ({len(records)} sequences, length={seq_len})")

    selected_record = None
    if target_id:
        # Matched the way steps 4b-6 match the root (GCA/GCF pairs, .fna/.fasta suffixes): EcoSim
        # takes the first record as its outgroup, so it has to be the genome the tree is rooted on.
        root = _resolve_outgroup_name(target_id, [r[0] for r in records])
        selected_record = next((r for r in records if r[0] == root), None)
        if selected_record is None:
            # Step 6 cannot match this id either: stop here, not after the tree is built on another root.
            print(f"❌ Outgroup '{target_id}' could not be matched to any sequence in the alignment.")
            print(f"   Alignment contains {len(records)} sequences.")
            return False
        print(f"✅ Found target sequence to move to top: {selected_record[0]}")

    if selected_record is None:
        # Fall back to the record with the largest numeric value in its ID.
        selected_record = max(records, key=lambda r: get_numeric_value(r[0]))
        print(f"✅ Found sequence with largest numerical value: {selected_record[0]}")

    # Put the selected record at the top and the others in name order: Panaroo writes the rows in a
    # different order on every run, and step 4b makes the first row of a clone group its representative.
    other_records = sorted((r for r in records if r[0] != selected_record[0]), key=lambda r: r[0])
    final_records = [selected_record] + other_records
    
    print(f"Writing {len(final_records)} sequences to {output_fasta}...")
    
    # Write the new file
    with open(output_fasta, "w") as out_f:
        for _, title, seq in final_records:
            out_f.write(f">{title}\n{seq}\n")
        
    print("✅ Done! The selected sequence is now at the top of the file.")
    return True

if __name__ == "__main__":
    # Example usage:
    # python move_largest_numeric.py input.fasta output.fasta
    
    if len(sys.argv) != 3:
        print("Usage: python move_largest_numeric.py <input_fasta> <output_fasta>")
        print("Example: python move_largest_numeric.py Bordetella_pertussis.fasta Bordetella_pertussis_sorted.fasta")
        sys.exit(1)
        
    input_fasta = sys.argv[1]
    output_fasta = sys.argv[2]
    
    move_largest_numeric_to_top(input_fasta, output_fasta)
