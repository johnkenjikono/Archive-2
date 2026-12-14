import sys
import re
from Bio import SeqIO
from Bio import Phylo

def _normalize_outgroup_id(text):
    cleaned = text.strip().split()[0]
    cleaned = re.sub(r"\.(fasta|fa|fna)$", "", cleaned, flags=re.IGNORECASE)
    return cleaned


def _resolve_outgroup_name(requested_outgroup, leaf_names):
    if not requested_outgroup:
        return None

    normalized = _normalize_outgroup_id(requested_outgroup)
    leaf_set = set(leaf_names)

    if normalized in leaf_set:
        return normalized

    if normalized.startswith("GCF_"):
        swapped = "GCA_" + normalized[4:]
        if swapped in leaf_set:
            return swapped
    elif normalized.startswith("GCA_"):
        swapped = "GCF_" + normalized[4:]
        if swapped in leaf_set:
            return swapped

    accession_match = re.search(r"(GC[AF]_\d+\.\d+)", normalized)
    accession = accession_match.group(1) if accession_match else normalized
    for leaf in leaf_names:
        if accession in str(leaf):
            return leaf

    return None


def _split_key(side, leaves, anchor):
    """A bipartition's name whichever side it is read from: the side without the anchor leaf."""
    return leaves - side if anchor in side else side


def branch_support_by_split(support_tree):
    """
    {bipartition: support} for the internal branches of the tree VeryFastTree/FastTree wrote, and its leaves.

    A support value belongs to a branch, and a branch is the split of the leaves it makes. Newick stores the
    value on the node at one end of it, which is the right place only for the rooting the file was written
    in. Keyed by the split, a value can be read back for any other rooting of the same tree.
    """
    leaves = frozenset(t.name for t in support_tree.get_terminals())
    anchor = min(leaves)
    found, clash = {}, set()
    for clade in support_tree.get_nonterminals():
        if clade is support_tree.root or clade.confidence is None:
            continue
        side = frozenset(t.name for t in clade.get_terminals())
        if len(side) < 2 or len(leaves - side) < 2:
            continue  # a leaf's own branch: every tree has it, so it has nothing to support
        key = _split_key(side, leaves, anchor)
        # The two children of a rooted file's root are one branch; if they disagree, neither is trusted.
        if key in found and found[key] != clade.confidence:
            clash.add(key)
        found[key] = clade.confidence
    for key in clash:
        del found[key]
    return found, leaves


def map_branch_support(tree, support_tree):
    """
    {clade of tree: support of the branch above it}, read from support_tree by bipartition.

    tree is any rooting of support_tree (the rerooted tree EcoSim was given). Node order and the values the
    rooted file may carry are ignored. A clade is left out, never guessed, when its split is not in
    support_tree, when it is a leaf, or when it is the root. Both children of a root that splits the ingroup
    are the same branch and get the same value. The trees must have the same leaves: with a leaf missing
    from either, a split of one is not a split of the other, and nothing is mapped.
    """
    by_split, leaves = branch_support_by_split(support_tree)
    if not by_split or leaves != frozenset(t.name for t in tree.get_terminals()):
        return {}
    # A leaf name used twice makes two different splits look like one set of names.
    if len(leaves) != support_tree.count_terminals() or len(leaves) != tree.count_terminals():
        return {}
    anchor = min(leaves)
    below, mapped = {}, {}
    for clade in tree.find_clades(order="postorder"):
        below[clade] = (frozenset([clade.name]) if clade.is_terminal()
                        else frozenset().union(*(below[c] for c in clade.clades)))
        if clade.is_terminal() or clade is tree.root:
            continue
        value = by_split.get(_split_key(below[clade], leaves, anchor))
        if value is not None:
            mapped[clade] = value
    return mapped


# SH-like local support (0-1): below WEAK a branch is drawn as doubtful, from STRONG up as well supported.
SUPPORT_WEAK, SUPPORT_STRONG = 0.7, 0.9


def read_branch_support(tree, support_tree_path, same_topology=False):
    """
    map_branch_support for the support tree in a file: {} when the file is missing or unreadable.

    same_topology is for a tree that may not be the one in the file (a replicate's own tree under
    --per-replicate-trees): values are given only if every internal branch of tree is in the support tree.
    A branch the two trees merely share would otherwise show the support it has in another alignment's tree.
    """
    import os
    if not os.path.exists(support_tree_path):
        return {}
    try:
        support_tree = Phylo.read(support_tree_path, "newick")
    except Exception as e:  # a damaged support tree costs the labels, not the figure
        print(f"Could not read {support_tree_path} ({e}); no node support values are shown.")
        return {}
    mapped = map_branch_support(tree, support_tree)
    # The figures present these as SH-like proportions and colour them by 0-1 cut-offs. Labels on another
    # scale (bootstrap percentages from another program, say) would be shown as something they are not.
    if any(not 0 <= value <= 1 for value in mapped.values()):
        print(f"{support_tree_path} has node labels outside 0-1, so they are not SH-like local supports; "
              "no node support values are shown.")
        return {}
    if same_topology:
        n = tree.count_terminals()
        if any(clade not in mapped for clade in tree.get_nonterminals()
               if clade is not tree.root and 1 < clade.count_terminals() < n - 1):
            return {}
    return mapped


def reroot_tree_by_first_fasta(fasta_file, tree_file, output_rooted_tree, outgroup_name=None):
    """
    Root a phylogenetic tree using the first sequence in a FASTA file as outgroup.
    """
    # 1. Read the outgroup name from the top of the FASTA file
    print(f"Reading FASTA file to find outgroup: {fasta_file}")

    if outgroup_name:
        print(f"Using requested outgroup: {outgroup_name}")
    else:
        try:
            # We only need the very first record
            first_record = next(SeqIO.parse(fasta_file, "fasta"))
        except StopIteration:
            print("❌ Fasta file is empty!")
            return False

        outgroup_name = first_record.id
        print(f"✅ Found outgroup at the top of the FASTA: {outgroup_name}")

# 2. Open the unrooted tree from FastTree
#     
    print(f"Reading unrooted tree: {tree_file}")
    try:
        tree = Phylo.read(tree_file, "newick")
    except Exception as e:
        print(f"❌ Error reading tree file: {e}")
        print(f"   Make sure FastTree completed successfully: {tree_file}")
        return False

    # Get all leaf names for debugging
    leaf_names = [clade.name for clade in tree.get_terminals()]

    resolved_outgroup = _resolve_outgroup_name(outgroup_name, leaf_names)
    if not resolved_outgroup:
        print(f"❌ Outgroup '{outgroup_name}' could not be matched to any tree leaf.")
        print(f"   Tree contains {len(leaf_names)} sequences.")
        return False

    if resolved_outgroup != outgroup_name:
        print(f"ℹ️  Matched outgroup '{outgroup_name}' to tree leaf '{resolved_outgroup}'")

    # 3. Root the tree with that outgroup
    print(f"Rooting the tree with outgroup '{resolved_outgroup}'...")
    try:
        # BioPython requires the exact leaf name to root
        tree.root_with_outgroup({"name": resolved_outgroup})
    except ValueError as e:
        print(f"❌ Error rooting tree: {e}")
        print(f"   Outgroup '{resolved_outgroup}' not found in tree!")
        print(f"   Tree contains {len(leaf_names)} sequences.")
        print(f"   Tip: Sequence IDs must match exactly (spaces, special chars count)")

        # Try to help find similar names
        close_matches = [name for name in leaf_names if outgroup_name.split()[0] in str(name)]
        if close_matches:
            print(f"   Did you mean one of these?")
            for match in close_matches[:5]:
                print(f"     - {match}")
        return False
    except Exception as e:
        print(f"❌ Unexpected error while rooting tree: {e}")
        return False

    # root_with_outgroup does not move support values along the rerooted path, so they would
    # sit on the wrong branches; drop them (ecotype support reads the unrooted FastTree tree, and
    # map_branch_support puts each value back on its branch of this tree for the plots).
    for clade in tree.find_clades():
        clade.confidence = None

    # 4. Save the new rooted tree
    print(f"Saving rerooted tree to {output_rooted_tree}")
    try:
        # Ten decimals, whatever Biopython's default is (five up to 1.87, eight significant digits from 1.88):
        # five would write every branch shorter than 0.000005 as zero, which is ten substitutions on a
        # two-megabase alignment, and a double-precision tree is built to keep exactly those branches.
        Phylo.write(tree, output_rooted_tree, "newick", format_branch_length="%1.10f")
        print("✅ Done! Tree successfully rerooted and ready for EcoSim!")
        return True
    except Exception as e:
        print(f"❌ Error writing tree file: {e}")
        return False

if __name__ == "__main__":
    if len(sys.argv) not in (4, 5):
        print("Usage: python reroot_tree.py <sorted_fasta_file> <unrooted_nwk_file> <output_rooted_nwk> [outgroup_id]")
        print("Example: python reroot_tree.py Bordetella_pertussis_sorted.fasta trees_final/Bordetella_pertussis_tree.nwk rerooted_trees/Bordetella_pertussis_rerooted_tree.nwk GCF_000217655.1.fna")
        sys.exit(1)

    fasta_file = sys.argv[1]
    tree_file = sys.argv[2]
    out_tree = sys.argv[3]
    outgroup = sys.argv[4] if len(sys.argv) == 5 else None
    reroot_tree_by_first_fasta(fasta_file, tree_file, out_tree, outgroup_name=outgroup)