package SketchingTest;

import Sketching.*;

import org.junit.jupiter.api.Test;

import java.util.HashSet;
import java.util.Set;

import static org.junit.jupiter.api.Assertions.*;

/** Part 3: Jaccard estimate and Mash distance */
class MashDistanceTest {

    private static Sketch fromHashes(int s, long... values) {
        var b = new SketchBuilder("x", 3, s);
        for (long h : values)
            b.addHash(h);
        return b.build();
    }

    /**
     * Handout Figure 14.2: A = GATACAGGTC, B = CAGATACAAT, k = 3, s = 4, made-up hash values.
     * S(A) = {4,7,9,12}, S(B) = {4,5,7,8}, merged = {4,5,7,8}, shared = {4,7}: J^ = 2/4 = 0.5.
     * (true J = 5/11 = 0.45; the biased "Jaccard of the sketches" would be 2/6 = 0.33)
     */
    @Test
    void figure14_2() {
        var a = fromHashes(4, 9, 19, 65, 4, 7, 12, 31, 58);   // GGT AGG GTC | ACA GAT TAC ATA CAG
        var b = fromHashes(4, 4, 7, 12, 31, 58, 5, 8, 44);    // ACA GAT TAC ATA CAG | AAT AGA CAA
        assertArrayEquals(new long[]{4, 7, 9, 12}, a.getHashes());
        assertArrayEquals(new long[]{4, 5, 7, 8}, b.getHashes());
        var c = MashDistance.compare(a, b);
        assertEquals(2, c.shared());
        assertEquals(4, c.mergedSize());
        assertEquals(0.5, c.jaccard(), 1e-12);
    }

    /**
     * Handout Exercise 14.1, with the "digits" hash A=1, C=2, G=3, T=4 (non-canonical k-mers):
     * x = AAGGTATG: AAG 113, AGG 133, GGT 334, GTA 341, TAT 414, ATG 143
     * y = AAGGTCTA: AAG 113, AGG 133, GGT 334, GTC 342, TCT 424, CTA 241
     * true J = 3/9. s=4: S(x)={113,133,143,334}, S(y)={113,133,241,334},
     * merged={113,133,143,241}, shared 2 -> J^=0.5. With s=9 the sketch is the whole set: J^=3/9.
     */
    @Test
    void exercise14_1() {
        long[] x = {113, 133, 334, 341, 414, 143};
        long[] y = {113, 133, 334, 342, 424, 241};
        assertEquals(0.5, MashDistance.jaccard(fromHashes(4, x), fromHashes(4, y)), 1e-12);
        assertEquals(3.0 / 9.0, MashDistance.jaccard(fromHashes(9, x), fromHashes(9, y)), 1e-12);
    }

    /** Exercise 14.4(b): k = 21 and J^ = 1, 0.5, 0.1 */
    @Test
    void mashDistanceFormula() {
        assertEquals(0.0, MashDistance.mashDistance(1.0, 21), 1e-12);
        assertEquals(Math.log(1.5) / 21, MashDistance.mashDistance(0.5, 21), 1e-12); // 0.01931
        assertEquals(Math.log(5.5) / 21, MashDistance.mashDistance(0.1, 21), 1e-12); // 0.08118
        assertEquals(1.0, MashDistance.mashDistance(0.0, 21), 1e-12); // no shared k-mers
    }

    /**
     * Real Mash 2.3 output from our benchmark (benchmark/mash_distances.txt, k=21, s=1000):
     * shared hashes -> Mash distance. Our formula must give the same numbers.
     */
    @Test
    void sameDistancesAsMashOnRealGenomes() {
        assertEquals(0.0227838, MashDistance.mashDistance(449 / 1000.0, 21), 5e-7); // E. coli K-12 vs E. coli O157
        assertEquals(0.182269, MashDistance.mashDistance(11 / 1000.0, 21), 5e-6);   // E. coli K-12 vs Salmonella
        assertEquals(0.191731, MashDistance.mashDistance(9 / 1000.0, 21), 5e-6);    // E. coli O157 vs Salmonella
        assertEquals(0.295981, MashDistance.mashDistance(1 / 1000.0, 21), 5e-6);    // S. aureus vs B. subtilis
        assertEquals(1.0, MashDistance.mashDistance(0 / 1000.0, 21));               // E. coli vs B. subtilis
    }

    @Test
    void identicalGenomesHaveDistanceZero() {
        var seq = TestKmers.randomDna(10_000, 3);
        var a = TestKmers.sketch("a", seq, 21, 1000);
        var b = TestKmers.sketch("b", seq, 21, 1000);
        assertEquals(1.0, MashDistance.jaccard(a, b));
        assertEquals(0.0, MashDistance.distance(a, b));
    }

    @Test
    void symmetric() {
        var a = TestKmers.sketch("a", TestKmers.randomDna(20_000, 4), 21, 1000);
        var b = TestKmers.sketch("b", TestKmers.mutate(TestKmers.randomDna(20_000, 4), 0.02, 5), 21, 1000);
        assertEquals(MashDistance.compare(a, b), MashDistance.compare(b, a));
    }

    @Test
    void unrelatedGenomesHaveDistanceOne() {
        var a = TestKmers.sketch("a", TestKmers.randomDna(20_000, 6), 21, 1000);
        var b = TestKmers.sketch("b", TestKmers.randomDna(20_000, 7), 21, 1000);
        assertEquals(0, MashDistance.compare(a, b).shared());
        assertEquals(1.0, MashDistance.distance(a, b));
    }

    @Test
    void rejectsIncompatibleSketches() {
        var seq = TestKmers.randomDna(1000, 8);
        assertThrows(IllegalArgumentException.class,
                () -> MashDistance.compare(TestKmers.sketch("a", seq, 21, 100), TestKmers.sketch("b", seq, 15, 100)));
    }

    /**
     * Planted mutation rates (sheet, Part 6): mutate a random genome at rate d, compute the EXACT
     * Jaccard index from the full k-mer sets, and check that (1) the sketch estimate is close to it,
     * error O(1/sqrt(s)), and (2) the Mash distance is close to the planted rate d.
     */
    @Test
    void plantedMutationRates() {
        int k = 21, s = 1000;
        var genome = TestKmers.randomDna(500_000, 9);
        for (double d : new double[]{0.001, 0.01, 0.03, 0.05}) {
            var mutant = TestKmers.mutate(genome, d, 10);

            double exact = exactJaccard(genome, mutant, k);
            var c = MashDistance.compare(TestKmers.sketch("g", genome, k, s), TestKmers.sketch("m", mutant, k, s));

            assertEquals(exact, c.jaccard(), 3 / Math.sqrt(s), "Jaccard estimate for d=" + d);
            assertEquals(d, c.distance(), 0.25 * d + 0.002, "Mash distance for d=" + d);
        }
    }

    static double exactJaccard(String a, String b, int k) {
        Set<Long> ka = new HashSet<>(), kb = new HashSet<>();
        TestKmers.forEachCanonical(a, k, ka::add);
        TestKmers.forEachCanonical(b, k, kb::add);
        var union = new HashSet<>(ka);
        union.addAll(kb);
        ka.retainAll(kb);
        return (double) ka.size() / union.size();
    }
}