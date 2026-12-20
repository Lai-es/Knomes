package Phylogeny;

import Input.FastaRecord;
import Phylogeny.UPGMA.UPGMANode;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import Phylogeny.DistanceMatrix.MinMatrixResult;
import Phylogeny.DistanceMatrix.FlatMatrix;

import static Phylogeny.DistanceMatrix.reduceMatrix;
import static Phylogeny.DistanceMatrix.searchDistanceMatrix;
import static Phylogeny.Node.disconnect;

/** Implementation of the Single Linkage Clustering method at a distance threshold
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
        // Active clusters, same order as the rows/columns of the working matrix
        List<SLCNode> clusters = initializeClusters(taxa, SLCNode::new);

        FlatMatrix workingMatrix = matrix;

        super.startTimers();//start timers for the merges

        while (clusters.size() > 1) {
            // 1. Find the pair (i, j), i < j, with the minimum distance
            MinMatrixResult smallestEntry = searchDistanceMatrix(workingMatrix);
            int minI = smallestEntry.minI();
            int minJ = smallestEntry.minJ();
            double minDist = smallestEntry.minDist();

            // 2. Create the new internal node
            SLCNode a = clusters.get(minI);
            SLCNode b = clusters.get(minJ);
            SLCNode merged = new SLCNode(a, b, minDist);

            // 3. Compute the distances from the new cluster to all remaining clusters k:
            //    d(new,k) = min(d(k, i), d(k, j))   <-- single linkage
            double[] mergedDistances = new double[workingMatrix.size()-2];
            for (int i = 0, counter = 0; i < workingMatrix.size(); i++) {
                if (i == minI || i == minJ) continue;
                mergedDistances[counter] = Math.min(workingMatrix.get(i, minI), workingMatrix.get(i, minJ));
                counter++;
            }

            // 4. Update the working matrix and the cluster list
            //    (remove i and j, append merged and its new row/column at the end)
            workingMatrix = reduceMatrix(workingMatrix, minI, minJ, mergedDistances);
            updateClusters(clusters, minJ, minI, merged, taxa.size(), 2);
        }

        return clusters.getFirst();
    }

    /** Cuts the finished tree at {@code distanceThreshold}, detaches each cluster
     *  from the rest of the tree and returns one root node per cluster. */
    public List<SLCNode> getClusters(SLCNode root) {
        List<SLCNode> clusters = new ArrayList<>();
        Map<SLCNode, SLCNode> parentOf = new LinkedHashMap<>();

        collectClusters(root, null, clusters, parentOf);
        detach(parentOf); // second pass, so no edge list is modified while iterating

        return clusters;
    }

    private void collectClusters(SLCNode node, SLCNode parent, List<SLCNode> result, Map<SLCNode, SLCNode> parentOf) {
        if (node.isLeaf() || node.getHeight() <= (float) distanceThreshold / 2.0) {
            result.add(node);
            if (parent != null) {
                parentOf.put(node, parent); // remember where to cut later
            }
            return;
        }

        for (var edge : node.getEdges()) {
            SLCNode child = (SLCNode) edge.getTarget();
            if (child == parent) continue;
            collectClusters(child, node, result, parentOf);
        }
    }

    /** Removes the edge between each cluster root and its parent, in both directions. */
    private void detach(Map<SLCNode, SLCNode> parentOf) {
        for (var entry : parentOf.entrySet()) {
            SLCNode cluster = entry.getKey();
            SLCNode parent = entry.getValue();

            disconnect(cluster, parent);
        }
    }
}
