package SketchingTest;

import Input.FastaRecord;
import Input.Input;
import Sketching.*;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import static org.junit.jupiter.api.Assertions.*;

/** Wiring Parts 1-3: from sequences (and FASTA files) to the Mash distance */
class SequenceComparisonTest {

    /** compare(String, String) gives the same result as sketching both strings by hand */
    @Test
    void compareTwoStrings() {
        var seqA = TestKmers.randomDna(50_000, 11);
        var seqB = TestKmers.mutate(seqA, 0.02, 12);

        var direct = MashDistance.compare(seqA, seqB, 21, 1000);
        var byHand = MashDistance.compare(SketchBuilder.fromSequence("A", seqA, 21, 1000),
                SketchBuilder.fromSequence("B", seqB, 21, 1000));
        assertEquals(byHand, direct);
    }

    /** without k and s, Mash's defaults k = 21, s = 1000 are used */
    @Test
    void defaultsAreK21AndS1000() {
        var seqA = TestKmers.randomDna(20_000, 13);
        var seqB = TestKmers.mutate(seqA, 0.01, 14);
        assertEquals(MashDistance.compare(seqA, seqB, 21, 1000), MashDistance.compare(seqA, seqB));
    }

    @Test
    void identicalStringsHaveDistanceZero() {
        var seq = TestKmers.randomDna(10_000, 15);
        assertEquals(0.0, MashDistance.compare(seq, seq).distance());
    }

    /** a genome with several records: k-mers never span two records */
    @Test
    void severalRecordsMakeOneSketch() {
        // k = 3: record 1 has AAC, ACC; record 2 has GGG. Across the boundary: CCG, CGG (must not count)
        var records = List.of(new FastaRecord("chromosome", "AACC"), new FastaRecord("plasmid", "GGG"));
        var sketch = SketchBuilder.fromRecords("genome", records, 3, 100);

        var expected = new SketchBuilder("genome", 3, 100);
        expected.addSequence("AACC");
        expected.addSequence("GGG");
        assertArrayEquals(expected.build().getHashes(), sketch.getHashes());
        assertEquals(3, sketch.size()); // AAC, ACC (=GGT), GGG (=CCC): 3 distinct canonical 3-mers
    }

    /** end to end: two genomes in FASTA files -> Part 1 reads them -> sketches -> Mash distance */
    @Test
    void fastaFilesToMashDistance(@TempDir Path dir) throws Exception {
        var genome = TestKmers.randomDna(200_000, 16);
        var mutant = TestKmers.mutate(genome, 0.01, 17);
        var fileA = dir.resolve("a.fasta");
        var fileB = dir.resolve("b.fasta");
        Files.writeString(fileA, ">genomeA\n" + genome + "\n");
        Files.writeString(fileB, ">genomeB\n" + mutant + "\n");

        var a = SketchBuilder.fromRecords("A", Input.readFasta(fileA.toString()), 21, 1000);
        var b = SketchBuilder.fromRecords("B", Input.readFasta(fileB.toString()), 21, 1000);
        assertEquals(0.01, MashDistance.distance(a, b), 0.004); // planted rate 1%
    }
}
