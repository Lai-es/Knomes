package SketchingTest;

import Sketching.*;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.nio.file.Path;
import java.util.ArrayList;
import java.util.TreeSet;

import static org.junit.jupiter.api.Assertions.*;

/** Part 2b and 2c: the bottom-s sketch, and saving/loading */
class SketchTest {

    /** keeps the s smallest DISTINCT values, in ascending order, whatever the input order */
    @Test
    void keepsTheSSmallestDistinctValues() {
        var b = new SketchBuilder("x", 3, 4);
        for (long h : new long[]{65, 4, 19, 9, 4, 58, 7, 31, 12, 9})
            b.addHash(h);
        assertArrayEquals(new long[]{4, 7, 9, 12}, b.build().getHashes());
    }

    /** fewer distinct values than s: the sketch simply holds all of them */
    @Test
    void smallGenomeGivesSmallerSketch() {
        var b = new SketchBuilder("x", 3, 10);
        for (long h : new long[]{5, 3, 5, 1})
            b.addHash(h);
        assertArrayEquals(new long[]{1, 3, 5}, b.build().getHashes());
    }

    /** hash values are compared as unsigned numbers: a "negative" long is a large value */
    @Test
    void ordersHashValuesAsUnsigned() {
        var b = new SketchBuilder("x", 3, 2);
        for (long h : new long[]{-1L, 5, Long.MIN_VALUE, 3})
            b.addHash(h);
        assertArrayEquals(new long[]{3, 5}, b.build().getHashes());
    }

    /** Algorithm 14.1 gives the same result as the brute force: hash all, sort, take s */
    @Test
    void agreesWithBruteForce() {
        int k = 21, s = 1000;
        var seq = TestKmers.randomDna(50_000, 1);
        var hasher = new KmerHasher(k);
        var all = new TreeSet<Long>(Long::compareUnsigned);
        TestKmers.forEachCanonical(seq, k, code -> all.add(hasher.hash(code)));
        var expected = all.stream().limit(s).mapToLong(Long::longValue).toArray();

        assertArrayEquals(expected, TestKmers.sketch("x", seq, k, s).getHashes());
    }

    /** canonical k-mers: a genome and its reverse complement have the same sketch */
    @Test
    void reverseComplementGivesSameSketch() {
        var seq = TestKmers.randomDna(20_000, 2);
        var a = TestKmers.sketch("x", seq, 21, 500);
        var b = TestKmers.sketch("x", TestKmers.reverseComplement(seq), 21, 500);
        assertArrayEquals(a.getHashes(), b.getHashes());
    }

    @Test
    void saveAndLoadRoundTrip(@TempDir Path dir) throws Exception {
        var sketches = new ArrayList<Sketch>();
        for (int i = 0; i < 3; i++)
            sketches.add(TestKmers.sketch("genome" + i, TestKmers.randomDna(5000, i), 21, 1000));
        var file = dir.resolve("test.sketch");
        Sketch.save(sketches, file);
        assertEquals(sketches, Sketch.load(file));
    }

    @Test
    void loadRejectsOtherFiles(@TempDir Path dir) throws Exception {
        var file = dir.resolve("not-a-sketch.txt");
        java.nio.file.Files.writeString(file, ">seq\nACGT\n");
        assertThrows(java.io.IOException.class, () -> Sketch.load(file));
    }

    @Test
    void rejectsInvalidParameters() {
        assertThrows(IllegalArgumentException.class, () -> new SketchBuilder("x", 33, 1000));
        assertThrows(IllegalArgumentException.class, () -> new SketchBuilder("x", 21, 0));
        assertThrows(IllegalArgumentException.class, () -> new Sketch("x", 21, 2, 42, new long[]{1, 2, 3}));
        assertThrows(IllegalArgumentException.class, () -> new Sketch("x", 21, 3, 42, new long[]{2, 1}));
    }
}