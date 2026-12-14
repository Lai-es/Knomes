package Kmers;

import org.junit.jupiter.api.Test;
import java.util.List;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;

public class KmersTest {

    @Test
    void testBasicKmerGeneration() {
        List<String> expected = List.of("ATG", "TGC", "GCA", "CAT");
        List<String> actual = Kmers.generateKmers("ATGCAT", 3);
        assertEquals(expected, actual);
    }

    @Test
    void testReverseComplement() {
        assertEquals("CAT", Kmers.reverseComplement("ATG"));
    }

    @Test
    void testCanonicalOriginalSmaller() {
        assertEquals("ATG", Kmers.canonicalKmer("ATG"));
    }

    @Test
    void testCanonicalReverseSmaller() {
        assertEquals("GCA", Kmers.canonicalKmer("TGC"));
    }

    @Test
    void testCanonicalEqual() {
        assertEquals("AT", Kmers.canonicalKmer("AT"));
    }

    @Test
    void testEncodeATG() {
        assertEquals(14L, Kmers.encodeKmer("ATG"));
    }

    @Test
    void testEncodeACG() {
        assertEquals(6L, Kmers.encodeKmer("ACG"));
    }

    @Test
    void testEncodeLowercase() {
        assertEquals(14L, Kmers.encodeKmer("atg"));
    }

    @Test
    void testEncodeInvalidNucleotide() {
        assertThrows(IllegalArgumentException.class,
                () -> Kmers.encodeKmer("ANG"));
    }

    @Test
    void testEncodeMaximumLength() {
        assertEquals(-1L, Kmers.encodeKmer("T".repeat(32)));
    }

    @Test
    void testEncodeExceedsMaximumLength() {
        assertThrows(IllegalArgumentException.class,
                () -> Kmers.encodeKmer("A".repeat(33)));
    }

    @Test
    void testEncodeEmptyKmer() {
        assertThrows(IllegalArgumentException.class,
                () -> Kmers.encodeKmer(""));
    }

    @Test
    void testRollingCanonicalKmers() {
        assertEquals(List.of(14L, 36L, 36L, 14L),
                Kmers.generateCanonicalKmers("ATGCAT", 3));
    }

    @Test
    void testRollingLowercase() {
        assertEquals(List.of(14L, 36L, 36L, 14L),
                Kmers.generateCanonicalKmers("atgcat", 3));
    }

    @Test
    void testRollingAmbiguousBase() {
        assertEquals(List.of(14L, 36L),
                Kmers.generateCanonicalKmers("ATGNGCA", 3));
    }

    @Test
    void testSequenceShorterThanK() {
        assertEquals(List.of(),
                Kmers.generateCanonicalKmers("AT", 3));
    }

    @Test
    void testEmptySequence() {
        assertEquals(List.of(),
                Kmers.generateCanonicalKmers("", 3));
    }

    @Test
    void testMinimumK() {
        assertEquals(List.of(0L, 1L, 1L, 0L),
                Kmers.generateCanonicalKmers("ACGT", 1));
    }

    @Test
    void testMaximumK() {
        assertEquals(List.of(0L),
                Kmers.generateCanonicalKmers("T".repeat(32), 32));
    }

    @Test
    void testInvalidKZero() {
        assertThrows(IllegalArgumentException.class,
                () -> Kmers.generateCanonicalKmers("ATGC", 0));
    }

    @Test
    void testInvalidKAbove32() {
        assertThrows(IllegalArgumentException.class,
                () -> Kmers.generateCanonicalKmers("ATGC", 33));
    }

    @Test
    void testRollingAgainstBasicImplementation() {

        String sequence = "ATGCGTACGTTAGC";
        int k = 4;

        List<Long> expected = Kmers.generateKmers(sequence, k)
                .stream()
                .map(Kmers::canonicalKmer)
                .map(Kmers::encodeKmer)
                .toList();

        assertEquals(expected,
                Kmers.generateCanonicalKmers(sequence, k));
    }

    @Test
    void testMaximumKRollingUpdate() {

        String sequence = "T".repeat(32) + "C";

        assertEquals(List.of(0L, Long.MIN_VALUE),
                Kmers.generateCanonicalKmers(sequence, 32));
    }

    @Test
    void testMaximumKAgainstBasicImplementation() {

        String sequence = "ATGC".repeat(10);
        int k = 32;

        List<Long> expected = Kmers.generateKmers(sequence, k)
                .stream()
                .map(Kmers::canonicalKmer)
                .map(Kmers::encodeKmer)
                .toList();

        assertEquals(expected,
                Kmers.generateCanonicalKmers(sequence, k));
    }
}