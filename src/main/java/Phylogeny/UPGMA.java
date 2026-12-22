package Phylogeny;

import java.util.List;

import IO.FastaRecord;
import Phylogeny.DistanceMatrix.MinMatrixResult;
import Phylogeny.DistanceMatrix.FlatMatrix;

import static Phylogeny.DistanceMatrix.reduceMatrix;
import static Phylogeny.DistanceMatrix.searchDistanceMatrix;

/** Implementation of the Unweighted Pair Group method with Arithmetic mean
 * <p>
 * Sokal, Michener (1958). "A statistical method for evaluating systematic relationships".
 * University of Kansas Science Bulletin. 38: 1409–1438.
 * @author Elias Riedling
 */
public class UPGMA extends AgglomerativeTreeBuilder {

    public static class UPGMANode extends Node {

        private final double height;
        private final int size;

        /** Leaf constructor. */
        public UPGMANode(String label) {
            super(label);
            this.height = 0.0;
            this.size = 1;
        }

        /** Merge constructor: joins two clusters at the given distance. */
        public UPGMANode(UPGMANode a, UPGMANode b, double distance) {
            super(null);
            this.height = distance / 2.0;
            this.size = a.size + b.size;
            connect(this, a, this.height - a.height);
            connect(this, b, this.height - b.height);
        }

        public double getHeight() { return height; }
        public int getSize() { return size; }
    }

    @Override
    public Node buildTree(FlatMatrix matrix, List<FastaRecord> taxa) {
        long startTime = System.nanoTime();
        System.out.print("\tInitializing Clusters... ");
        // Active clusters, same order as the rows/columns of the working matrix
        List<UPGMANode> clusters = initializeClusters(taxa, UPGMANode::new);

        System.out.println(formatDuration(System.nanoTime() - startTime));

        FlatMatrix workingMatrix = matrix;

        super.startTimers();//start timers for the merges

        while (clusters.size() > 1) {
            // 1. Find the pair (i, j), i < j, with the minimum distance
            MinMatrixResult smallestEntry = searchDistanceMatrix(workingMatrix);
            int minI = smallestEntry.minI();
            int minJ = smallestEntry.minJ();
            double minDist = smallestEntry.minDist();

            // 2. Create the parent node
            UPGMANode a = clusters.get(minI);
            UPGMANode b = clusters.get(minJ);
            UPGMANode merged = new UPGMANode(a, b, minDist);

            // 3. Compute the distances from the new cluster to all remaining clusters k:
            //    d(new,k) = (size_a * d(i,k) + size_b * d(j,k)) / (size_a + size_b)
            double[] mergedDistances = new double[workingMatrix.size()-2];
            for (int i = 0, counter = 0; i < workingMatrix.size(); i++) {
                if (i == minI || i == minJ) continue;
                mergedDistances[counter] = (a.getSize()*workingMatrix.dist(minI, i) + b.getSize()*workingMatrix.dist(minJ, i))/(a.getSize() + b.getSize());
                counter++;
            }

            // 4. Update the working matrix and the cluster list
            //    (remove i and j, append merged and its new row/column at the end)
            workingMatrix = reduceMatrix(workingMatrix, minI, minJ, mergedDistances);
            updateClusters(clusters, minJ, minI, merged, taxa.size(), 2);
        }

        return clusters.getFirst();
    }
}
