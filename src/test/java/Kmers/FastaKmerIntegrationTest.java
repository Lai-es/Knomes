package Kmers;

import Input.Input;
import Input.FastaRecord;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.nio.file.Files;
import java.nio.file.Path;
import java.io.IOException;
import java.util.List;

import static org.junit.jupiter.api.Assertions.assertEquals;

public class FastaKmerIntegrationTest {

    @TempDir
    Path tempDir;

    @Test
    void testFastaToCanonicalKmers() throws IOException {

        Path fastaFile = tempDir.resolve("sample.fasta");

        Files.writeString(fastaFile,
                ">Genome1\nATGCAT\n>Genome2\nACGT\n");

        List<FastaRecord> records =
                Input.readFasta(fastaFile.toString());

        assertEquals(2, records.size());

        assertEquals(List.of(14L, 36L, 36L, 14L),
                Kmers.generateCanonicalKmers(
                        records.get(0).getSequence(), 3));

        assertEquals(List.of(6L, 6L),
                Kmers.generateCanonicalKmers(
                        records.get(1).getSequence(), 3));
    }

    @Test
    void testNoKmersAcrossRecords() throws IOException {

        Path fastaFile = tempDir.resolve("short.fasta");

        Files.writeString(fastaFile,
                ">Genome1\nAT\n>Genome2\nGC\n");

        List<FastaRecord> records =
                Input.readFasta(fastaFile.toString());

        assertEquals(2, records.size());

        for (FastaRecord record : records) {

            assertEquals(List.of(),
                    Kmers.generateCanonicalKmers(
                            record.getSequence(), 3));
        }
    }
}
