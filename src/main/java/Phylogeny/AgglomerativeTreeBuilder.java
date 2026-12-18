package Phylogeny;

import Input.FastaRecord;
import Phylogeny.DistanceMatrix.FlatMatrix;

import java.util.LinkedList;
import java.util.List;
import java.util.Locale;// so the newick tree has no german commas as decimal seperators
import java.util.function.Function;

/** Builds a tree with NJ, UPGMA or SLC and their respective Node-classes.
 *  Writes the tree in Newick-format using in-order traversal
 *  @author Elias Riedling
 */
public abstract class AgglomerativeTreeBuilder {
    // can be implemented in O(n²) time?
    // Gronau I, Moran S (2007) Optimal implementations of UPGMA and other common clustering algorithms

    /** builds the tree using UPGMA, NJ or SLC
     * @param matrix distance matrix of the taxa
     * @param taxa   list of taxa of which to compute the tree
     * @return       UPGMA and SLC: root node <br>
     *               NJ: root node if specified, else middle node <br>
     */
    public abstract Node buildTree(FlatMatrix matrix, List<FastaRecord> taxa);

    /** Initializes a list of active clusters, same order as the input list
     * @param taxa List of taxa, which are to initialized
     * @param <N>  NJNode, UPGMANode, SLCNode
     * @return     List of initialized clusters
     */
    public static <N extends Node> List<N> initializeClusters(List<FastaRecord> taxa, Function<String, N> factory) {
        List<N> clusters = new LinkedList<>();
        for (FastaRecord taxon : taxa) {
            clusters.add(factory.apply(taxon.getName()));
        }
        return clusters;
    }

    /** Reduces the active cluster list by removing the two pre-merged clusters and adding the merged one
     * @param clusters list of active clusters
     * @param J        index of cluster to be removed
     * @param I        index of cluster to be removed
     * @param merged   merged node
     */
    public static <N extends Node> void updateClusters(List<N> clusters, int J, int I, N merged) {
        clusters.remove(Math.max(J, I)); // the bigger index has to be removed first, to not disturb the other index
        clusters.remove(Math.min(J, I));
        clusters.add(merged);
    }

    /** write newick format recursively by visiting each node, call the recursive function*/
    public static String writeNewick(Node root) {
        StringBuilder sb = new StringBuilder();
        if (root != null) {
            writeNode(root, null, null, sb);
        }
        sb.append(';');
        return sb.toString();
    }

    /**
     * Appends the Newick representation of the subtree rooted at node to the Stringbuilder.
     *
     * @param node         the node to write
     * @param cameFrom     the node we arrived from (null for the root); the edge back to it is skipped,
     *                     since edges are stored in both directions
     * @param branchLength length of the edge from `cameFrom` to `node` (null for the root, which has no branch length)
     * @param sb           the output buffer
     */
    private static void writeNode(Node node, Node cameFrom, Double branchLength, StringBuilder sb) {
        boolean first = true;        // true until the first child is written: decides between '(' and ','
        boolean hasChildren = false; // false for leaves: decides whether a closing ')' is needed

        // 1. write all children (every neighbor except the one we came from)
        for (Node.Edge edge : node.getEdges()) {
            if (edge.getTarget() == cameFrom) {
                continue; // this edge points back to the parent, so it's not a child
            }

            // The first child opens the group with '(', every further child is separated by ','
            sb.append(first ? '(' : ',');
            first = false;
            hasChildren = true;

            // Recurse into the child: this node becomes its cameFrom,
            // and the edge length becomes the child's branch length
            writeNode(edge.getTarget(), node, edge.getLength(), sb);
        }

        // 2. close the child group (only if there was one)
        if (hasChildren) {
            sb.append(')');
        }

        // 3. write the label, which comes after the children in Newick.
        // Internal nodes have a null label and are not written
        if (node.getLabel() != null) {
            sb.append(node.getLabel());
        }

        // 4. write the branch length to the parent as ":length".
        // Locale.US forces a decimal point instead of a decimal comma.
        // The root has no parent, so branchLength is null and nothing is written.
        if (branchLength != null) {
            sb.append(':').append(String.format(Locale.US, "%.4f", branchLength));
        }
    }
}
