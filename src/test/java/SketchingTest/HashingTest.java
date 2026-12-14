package SketchingTest;

import Sketching.*;

import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

/** Part 2a: the hash function */
class HashingTest {

    /**
     * Reference values from the Python package mmh3 (a wrapper around Appleby's C++ code):
     * mmh3.hash64(s, 42)[0]. Lengths 1..32 cover the body (16-byte blocks) and every tail case.
     */
    @Test
    void murmurMatchesReferenceImplementation() {
        Object[][] cases = {
                {"A", -1696587882828766936L},
                {"AC", -3090590323240909830L},
                {"ACG", 1731421407650554201L},
                {"ACGTACG", -2752173865147555840L},
                {"ACGTACGT", -7746822773740841063L},
                {"ACGTACGTA", 3684529260574405972L},
                {"ACGTACGTACGTACG", 5002160178696126918L},
                {"ACGTACGTACGTACGT", 4706917051267373191L},
                {"ACGTACGTACGTACGTA", -8926144075203461616L},
                {"GATTACAGATTACAGATTACA", -4059966855900799449L},
                {"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT", 2546988556465393638L},
        };
        for (var c : cases) {
            var bytes = ((String) c[0]).getBytes();
            assertEquals((long) c[1], MurmurHash3.hash64(bytes, 0, bytes.length, 42), "hash of " + c[0]);
        }
    }

    /** a k-mer gets the same hash whether given as text or as 2-bit code */
    @Test
    void codeAndTextGiveSameHash() {
        var hasher = new KmerHasher(21);
        var kmer = "GATTACAGATTACAGATTACA";
        long code = 0;
        for (char ch : kmer.toCharArray())
            code = (code << 2) | "ACGT".indexOf(ch);
        assertEquals(hasher.hash(kmer), hasher.hash(code));
    }

    /** similar k-mers (one letter different) must get unrelated hash values */
    @Test
    void oneLetterChangesTheHashCompletely() {
        var hasher = new KmerHasher(21);
        var a = hasher.hash("GATTACAGATTACAGATTACA");
        var b = hasher.hash("GATTACAGATTACAGATTACC");
        assertTrue(Long.bitCount(a ^ b) > 16, "about half of the 64 bits should differ");
    }

    /** a different seed gives a different hash function */
    @Test
    void seedChangesTheFunction() {
        assertNotEquals(new KmerHasher(5, 42).hash("ACGTA"), new KmerHasher(5, 7).hash("ACGTA"));
    }
}