package Kmers;

import org.junit.jupiter.api.Test;

import java.util.ArrayList;
import java.util.List;

import static org.junit.jupiter.api.Assertions.assertEquals;

public class StreamingKmerTest {

    @Test
    void testStreamingOutput() {

        List<Long> received = new ArrayList<>();

        Kmers.forEachCanonicalKmer(
                "ATGCAT", 3, received::add);

        assertEquals(
                List.of(14L, 36L, 36L, 14L), received);
    }

    @Test
    void testStreamingAmbiguousBase() {

        List<Long> received = new ArrayList<>();

        Kmers.forEachCanonicalKmer(
                "ATGNGCA", 3, received::add);

        assertEquals(List.of(14L, 36L), received);
    }

    @Test
    void testStreamingWithoutValidKmers() {

        List<Long> received = new ArrayList<>();

        Kmers.forEachCanonicalKmer(
                "AT", 3, received::add);

        assertEquals(List.of(), received);
    }
}