package Sketching;

/**
 * Part 3: the Jaccard estimate from two sketches and the Mash distance (handout 14.1.3, 14.1.5).
 * <p>
 * Input: two compatible sketches S(A), S(B) (same k, s, seed).
 * Output: the estimate J^(A,B) = |S(A u B) n S(A) n S(B)| / |S(A u B)|, where the merged sketch
 * S(A u B) is the s smallest values of S(A) u S(B); and the Mash distance
 * D = -(1/k) ln( 2J / (1+J) ).
 * <p>
 * Algorithm: both sketches are sorted, so we walk through them in parallel like the merge step of
 * merge sort, always taking the smaller value. Each value taken is one value of the merged sketch;
 * if it is in both sketches we count it as shared. We stop after s values. Time O(s).
 * <p>
 * Note: this is NOT |S(A) n S(B)| / |S(A) u S(B)| (the Jaccard index of the two sketches).
 * That would be biased, see the handout: Figure 14.2 gives 0.33 instead of 0.5.
 */
public final class MashDistance {
    /** Mash's defaults */
    public static final int DEFAULT_K = 21;
    public static final int DEFAULT_S = 1000;

    private MashDistance() {
    }

    /** the result of comparing two sketches: shared values and size of the merged sketch */
    public record Comparison(int shared, int mergedSize, int k) {
        /** the Jaccard estimate J^ = shared / mergedSize */
        public double jaccard() {
            return mergedSize == 0 ? 0.0 : (double) shared / mergedSize;
        }

        /** the Mash distance computed from the Jaccard estimate */
        public double distance() {
            return mashDistance(jaccard(), k);
        }

        /** e.g. "812/1000", as Mash prints it */
        public String sharedHashes() {
            return shared + "/" + mergedSize;
        }
    }

    /** merge the two sketches and count the values of the merged sketch that occur in both */
    public static Comparison compare(Sketch a, Sketch b) {
        if (!a.isCompatible(b))
            throw new IllegalArgumentException("incompatible sketches: " + a + " vs " + b);
        final int s = a.getS();
        int i = 0, j = 0;
        int shared = 0, merged = 0;

        while (merged < s && i < a.size() && j < b.size()) {
            int cmp = Long.compareUnsigned(a.get(i), b.get(j));
            if (cmp < 0)
                i++; // smallest value only in A
            else if (cmp > 0)
                j++; // smallest value only in B
            else { // the same value in both sketches: a shared k-mer
                i++;
                j++;
                shared++;
            }
            merged++;
        }
        // one sketch ran out (a genome with fewer than s k-mers): the rest of the other one
        // still belongs to the merged sketch, up to a total of s values
        if (merged < s)
            merged = Math.min(s, merged + (a.size() - i) + (b.size() - j));

        return new Comparison(shared, merged, a.getK());
    }

    /**
     * compare two sequences, one from each genome: sketch both, then compare the sketches.
     * Use distance() of the result for the Mash distance, jaccard() for the Jaccard estimate.
     */
    public static Comparison compare(String sequenceA, String sequenceB, int k, int s) {
        return compare(SketchBuilder.fromSequence("A", sequenceA, k, s),
                SketchBuilder.fromSequence("B", sequenceB, k, s));
    }

    /** compare two sequences with Mash's defaults k = 21, s = 1000 */
    public static Comparison compare(String sequenceA, String sequenceB) {
        return compare(sequenceA, sequenceB, DEFAULT_K, DEFAULT_S);
    }

    /** Jaccard estimate J^(A,B) */
    public static double jaccard(Sketch a, Sketch b) {
        return compare(a, b).jaccard();
    }

    /** Mash distance of the two genomes */
    public static double distance(Sketch a, Sketch b) {
        return compare(a, b).distance();
    }

    /**
     * D = -(1/k) ln( 2J / (1+J) ).
     * Edge cases as in Mash: J = 1 gives 0; J = 0 (log of 0 is -infinity) gives 1;
     * and the distance is capped at 1.
     */
    public static double mashDistance(double jaccard, int k) {
        if (jaccard < 0 || jaccard > 1)
            throw new IllegalArgumentException("Jaccard index must be in [0,1], got " + jaccard);
        if (jaccard == 1.0)
            return 0.0;
        if (jaccard == 0.0)
            return 1.0;
        var d = -Math.log(2 * jaccard / (1 + jaccard)) / k;
        return Math.min(d, 1.0);
    }
}
