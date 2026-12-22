package Phylogeny;

import IO.FastaRecord;
import Phylogeny.UPGMA.UPGMANode;

import java.util.*;
import java.util.stream.IntStream;

import Phylogeny.DistanceMatrix.FlatMatrix;

import static Phylogeny.Node.disconnect;

/** Implementation of the Single Linkage Clustering method at a distance threshold using SLINK
 * <p>
 * Sibson R (1973). "SLINK: an optimally efficient algorithm for the single-link cluster method".
 * The Computer Journal. 16 (1). British Computer Society: 30–34. doi:10.1093/comjnl/16.1.30.
 * @author Elias Riedling
 */
public class SLC extends AgglomerativeTreeBuilder {

    /** a clone of UPGMANode, we don't need the size variable but the rest is the same so we use it anyway :) */
    public static class SLCNode extends UPGMANode {

        /** Leaf constructor. */
        public SLCNode(String label) {
            super(label);
        }

        /** internal node constructor, same as UPGMA */
        public SLCNode(SLCNode a, SLCNode b, double minDist) {
            super(a, b, minDist);
        }
    }

    public SLC(double distanceThreshold) {
        this.distanceThreshold = distanceThreshold;
    }

    private final double distanceThreshold;

    @Override
    public Node buildTree(FlatMatrix matrix, List<FastaRecord> taxa) {
        long startTime = System.nanoTime();
        System.out.print("\tInitializing Clusters... ");
        int n = taxa.size();
        int[] pi = new int[n];
        double[] lambda = new double[n];
        System.out.println(formatDuration(System.nanoTime() - startTime));

        super.startTimers();

        computePointerRepresentation(matrix, pi, lambda);
        return buildFromPointers(taxa, pi, lambda);
    }

    /** Computes the SLINK pointer representation of the single linkage dendrogram.
     * Points are inserted one at a time, and each insertion updates the
     * hierarchy of all earlier points.
     *
     * @param matrix pairwise distances between the taxa
     * @param pi     output: pi[j] is the largest index of the cluster that j joins
     * @param lambda output: lambda[j] is the distance at which j joins that cluster
     */
    private void computePointerRepresentation(FlatMatrix matrix, int[] pi, double[] lambda) {
        int n = pi.length;
        // m[j]: distance from the new point i to the cluster represented by j
        double[] m = new double[n];

        for (int i = 0; i < n; i++) {
            // The new point starts as its own representative and never merges (yet)
            pi[i] = i;
            lambda[i] = Double.POSITIVE_INFINITY;

            // Start with the direct distances from i to all earlier points
            for (int j = 0; j < i; j++) {
                m[j] = matrix.dist(i, j);
            }

            // Ascending order: since pi[j] > j, m[j] is final before it is used
            for (int j = 0; j < i; j++) {
                if (lambda[j] >= m[j]) {
                    // i reaches j's cluster before j's old merge:
                    // hand the old merge height on to the old target,
                    // then let j join i at the smaller height
                    m[pi[j]] = Math.min(m[pi[j]], lambda[j]);
                    lambda[j] = m[j];
                    pi[j] = i;
                } else {
                    // j's old merge stays, but its target may now be closer to i
                    m[pi[j]] = Math.min(m[pi[j]], m[j]);
                }
            }

            // If j's target now merges at or below j's own height,
            // i is in that cluster too and is its new largest index
            for (int j = 0; j < i; j++) {
                if (lambda[j] >= lambda[pi[j]]) {
                    pi[j] = i;
                }
            }
            printProgressPercent(i, n, 1);
        }
    }

    /** Builds the phylogenetic tree from the SLINK pointer representation.
     * Merges are applied from the smallest to the largest distance, so both
     * child subtrees are complete before their parent node is created.
     *
     * @param taxa   the input taxa, in the same order as the matrix rows
     * @param pi     pi[j] is the largest index of the cluster that j joins
     * @param lambda lambda[j] is the distance at which j joins that cluster
     * @return the root of the tree
     */
    private SLCNode buildFromPointers(List<FastaRecord> taxa, int[] pi, double[] lambda) {
        int n = taxa.size();
        // nodes.get(x) is the subtree built so far for the cluster whose largest index is x
        List<SLCNode> nodes = initializeClusters(taxa, SLCNode::new);

        // Indices 0..n-2 by ascending merge distance.
        // n-1 is left out because it is the largest index overall, so it never joins another one, it is the root
        int[] order = IntStream.range(0, n - 1)
                .boxed()
                .sorted(Comparator.comparingDouble(j -> lambda[j]))
                .mapToInt(Integer::intValue)
                .toArray();

        for (int j : order) {
            // Join j's subtree with the subtree of its target
            SLCNode merged = new SLCNode(nodes.get(j), nodes.get(pi[j]), lambda[j]);

            // The merged cluster's largest index is pi[j], so store it there
            nodes.set(pi[j], merged);
        }

        // Every merge ends up in the cluster of the last index, which is the root
        return nodes.get(n - 1);
    }

    /** Cuts the finished tree at {@code distanceThreshold}, detaches each cluster
     *  from the rest of the tree and returns one root node per cluster. */
    public List<SLCNode> getClusters(SLCNode root) {
        List<SLCNode> clusters = new ArrayList<>();
        Map<SLCNode, SLCNode> parentOf = new LinkedHashMap<>();

        Deque<SLCNodeParent> stack = new ArrayDeque<>();
        stack.push(new SLCNodeParent(root, null));
        while (!stack.isEmpty()) {
            SLCNodeParent current = stack.pop();
            SLCNode node = current.node();
            SLCNode parent = current.parent();

            if (node.isLeaf() || node.getHeight() <= (float) distanceThreshold / 2.0) {
                clusters.add(node);
                if (parent != null) {
                    parentOf.put(node, parent); // remember where to cut later
                }
                continue;
            }

            List<SLCNode> children = new ArrayList<>();
            for (var edge : node.getEdges()) {
                SLCNode child = (SLCNode) edge.getTarget();
                if (child != parent) {
                    children.add(child);
                }
            }
            for (int i = children.size() - 1; i >= 0; i--) {
                stack.push(new SLCNodeParent(children.get(i), node));
            }
        }
        detach(parentOf); // second pass, so no edge list is modified while iterating

        return clusters;
    }

    private record SLCNodeParent(SLCNode node, SLCNode parent) {}

    /** Removes the edge between each cluster root and its parent, in both directions. */
    private void detach(Map<SLCNode, SLCNode> parentOf) {
        for (var entry : parentOf.entrySet()) {
            SLCNode cluster = entry.getKey();
            SLCNode parent = entry.getValue();

            disconnect(cluster, parent);
        }
    }
}
