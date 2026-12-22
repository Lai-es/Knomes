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
     *               NJ and BioNJ: root node if specified, else middle node <br>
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

    private static int lastPercentPrinted; //for remembering how much of the merges are done
    private static long startNanos; //start time of the tree-builing
    private static long lastPrintNanos; //timestamp of the last 10%-step

    /** Reduces the active cluster list by removing the two pre-merged clusters and adding the merged one.
     * @param clusters   list of active clusters
     * @param J          index of cluster to be removed
     * @param I          index of cluster to be removed
     * @param merged     merged node
     * @param numberTaxa the number of taxa to be merged in total
     * @param lastK      smallest cluster count at which a step still runs: 3 for NJ, 2 for UPGMA and SLC
     */
    protected static <N extends Node> void updateClusters(List<N> clusters, int J, int I, N merged, int numberTaxa, int lastK) {
        clusters.remove(Math.max(J, I)); // the bigger index has to be removed first, to not disturb the other index
        clusters.remove(Math.min(J, I));
        clusters.add(merged);

        printProgressPercent(clusters.size(), numberTaxa, lastK);
    }

    /** Prints out the progress of the clustering step every 10% done after each iteration of the clustering-loop */
    protected static void printProgressPercent(int clusterSize, int initialSize, int lastK) {
        // print out progress (end of each merge step)
        int progressPercent = calculateProgressPercent(initialSize, clusterSize, lastK);
        int decile = progressPercent / 10;
        if (decile > lastPercentPrinted) {
            lastPercentPrinted = decile;
            long now = System.nanoTime();
            if (decile >= 10) {
                System.out.println("\tFinished, totalling " + formatDuration(now - startNanos));
            } else {
                System.out.println("\tMerging... " + (decile * 10) + "% "
                        + formatDuration(now - lastPrintNanos));
            }
            lastPrintNanos = now;
        }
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

    /**
     * Progress in percent (0-100), weighted by the work per step.
     * NJ: a step with k clusters costs about k² (matrix scan).
     * UPGMA: about k (row-minimum cache, typical case).
     * SLINK: iteration i costs about i, so the expensive steps come last.
     *
     * @param n     total number of taxa
     * @param step  NJ/UPGMA: clusters left after the step; SLINK: index i of the finished iteration
     * @param lastK 3 = NJ, 2 = UPGMA, 1 = SLINK
     */
    private static int calculateProgressPercent(int n, int step, int lastK) {
        java.util.function.LongUnaryOperator work = (lastK == 3)
                ? m -> (m - 1) * m * (m + 1) / 6   // sum of k(k-1)/2 for k = 1..m
                : m -> m * (m + 1) / 2;            // sum of k for k = 1..m

        boolean isSlink = (lastK == 1);

        long total = isSlink
                ? work.applyAsLong(n - 1)
                : work.applyAsLong(n) - work.applyAsLong(lastK - 1);
        if (total <= 0) {
            return 100;
        }

        long done = isSlink
                ? work.applyAsLong(step)
                : work.applyAsLong(n) - work.applyAsLong(step);

        return (int) Math.min(100, 100.0 * done / total);
    }

    /** Formats a time in nanoseconds to a string */
    public static String formatDuration(long nanos) {
        long totalMs = nanos / 1_000_000;
        long min = totalMs / 60_000;
        long sec = (totalMs / 1000) % 60;
        long ms = totalMs % 1000;

        if (min > 0) {
            return "[" + min + " min, " + sec + " sec, " + ms + " ms]";
        }
        if (sec > 0) {
            return "[" + sec + " sec, " + ms + " ms]";
        }
        return "[" + ms + " ms]";
    }

    protected void startTimers() {
        lastPercentPrinted = 0;
        startNanos = System.nanoTime();
        lastPrintNanos = startNanos;
    }
}
