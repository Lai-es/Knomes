package Sketching;

/**
 * Part 2a: turns a canonical k-mer into a 64-bit hash value.
 * <p>
 * Input: a canonical k-mer, either as a 2-bit code in a long (from Part 1) or as text.
 * Output: h(z), the first 64 bits of MurmurHash3_x64_128 of the k-mer's letters, seed 42.
 * <p>
 * 2-bit code assumed from Part 1: A=0, C=1, G=2, T=3, first letter in the highest bits,
 * e.g. "ACG" = 00 01 10 = 6. With this code, numeric order equals lexicographic order,
 * so the canonical k-mer is simply min(code, reverseComplementCode).
 * <p>
 * Why hash the letters and not just the number? Hashing the ASCII letters "ACGT..." gives
 * exactly the same values as Mash (for k > 16, where Mash uses 64-bit hashes). That lets us
 * check our sketches value-by-value against Mash's.
 */
public final class KmerHasher {
    /** the seed Mash uses by default */
    public static final int DEFAULT_SEED = 42;

    private static final byte[] LETTERS = {'A', 'C', 'G', 'T'};

    private final int k;
    private final int seed;
    private final byte[] buffer; // reused for every k-mer, so no new objects per k-mer

    public KmerHasher(int k, int seed) {
        if (k < 1 || k > 32)
            throw new IllegalArgumentException("k must be in 1..32, got " + k);
        this.k = k;
        this.seed = seed;
        this.buffer = new byte[k];
    }

    public KmerHasher(int k) {
        this(k, DEFAULT_SEED);
    }

    public int getK() {
        return k;
    }

    public int getSeed() {
        return seed;
    }

    /**
     * hash a k-mer given as 2-bit code: decode it back to letters, then hash the letters
     */
    public long hash(long code) {
        for (int i = k - 1; i >= 0; i--) {
            buffer[i] = LETTERS[(int) (code & 3)]; // lowest 2 bits = last letter
            code >>>= 2;
        }
        return MurmurHash3.hash64(buffer, 0, k, seed);
    }

    /**
     * hash a k-mer given as text (upper case A,C,G,T). Used in tests and by hand checks.
     */
    public long hash(CharSequence kmer) {
        if (kmer.length() != k)
            throw new IllegalArgumentException("k-mer has length " + kmer.length() + ", expected " + k);
        for (int i = 0; i < k; i++)
            buffer[i] = (byte) kmer.charAt(i);
        return MurmurHash3.hash64(buffer, 0, k, seed);
    }
}