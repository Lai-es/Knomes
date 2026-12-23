package Phylogeny;

import Phylogeny.DistanceMatrix.FlatMatrix;
import IO.FastaRecord;

import java.util.ArrayDeque;
import java.util.Deque;
import java.util.Iterator;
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
     *               NJ and BioNJ: root node if specified, else middle node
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
                System.out.println("\tFinished merging, totalling " + formatDuration(now - startNanos));
            } else {
                System.out.println("\tMerging... " + (decile * 10) + "% "
                        + formatDuration(now - lastPrintNanos));
            }
            lastPrintNanos = now;
        }
    }

    /** Writes Newick format by visiting each node iteratively. */
    public static String writeNewick(Node root) {
        StringBuilder sb = new StringBuilder();
        if (root != null) {
            writeNode(root, sb);
        }
        sb.append(';');
        return sb.toString();
    }

    /**
     * Appends the Newick representation of the subtree rooted at node to the Stringbuilder.
     *
     * @param node the node to write
     * @param sb   the output buffer
     */
    private static void writeNode(Node node, StringBuilder sb) {
        Deque<NewickFrame> stack = new ArrayDeque<>();
        stack.push(new NewickFrame(node, null, null));

        while (!stack.isEmpty()) {
            NewickFrame frame = stack.peek();
            if (frame.edges.hasNext()) {
                Node.Edge edge = frame.edges.next();
                if (edge.getTarget() == frame.cameFrom) {
                    continue;
                }

                sb.append(frame.firstChild ? '(' : ',');
                frame.firstChild = false;
                frame.hasChildren = true;
                stack.push(new NewickFrame(edge.getTarget(), frame.node, edge.getLength()));
                continue;
            }

            stack.pop();
            if (frame.hasChildren) {
                sb.append(')');
            }
            if (frame.node.getLabel() != null) {
                sb.append(frame.node.getLabel());
            }
            if (frame.branchLength != null) {
                sb.append(':').append(String.format(Locale.US, "%.4f", frame.branchLength));
            }
        }
    }

    private static class NewickFrame {
        private final Node node;
        private final Node cameFrom;
        private final Double branchLength;
        private final Iterator<Node.Edge> edges;
        private boolean firstChild = true;
        private boolean hasChildren;

        private NewickFrame(Node node, Node cameFrom, Double branchLength) {
            this.node = node;
            this.cameFrom = cameFrom;
            this.branchLength = branchLength;
            this.edges = node.getEdges().iterator();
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
