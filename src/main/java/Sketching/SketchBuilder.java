package Sketching;

import Input.FastaRecord;
import Kmers.Kmers;

import java.util.List;
import java.util.TreeSet;

/**
 * Part 2b: builds the bottom-s sketch of one genome, Algorithm 14.1 of the handout.
 * <p>
 * Input: the canonical k-mers of a genome (one call of {@link #addKmer} per k-mer, in any order).
 * Output: a {@link Sketch}, the s smallest distinct hash values over all k-mers.
 * <p>
 * Data structure: Q is a sorted set (TreeSet) that never holds more than s values. Values are
 * ordered as UNSIGNED 64-bit numbers, as in Mash. We remember the current maximum of Q in a
 * plain long so that the common case "h is too big, ignore it" costs a single comparison.
 * <p>
 * Running time: O(n) hash computations, plus O(log s) per value that enters Q. Once Q is full,
 * only rarely does a new value beat the maximum, so in practice it is nearly linear in n.
 */
public final class SketchBuilder {
    private final String name;
    private final KmerHasher hasher;
    private final int s;

    private final TreeSet<Long> q = new TreeSet<>(Long::compareUnsigned);
    private long maxInQ; // valid only when q is not empty

    public SketchBuilder(String name, int k, int s, int seed) {
        if (s < 1)
            throw new IllegalArgumentException("sketch size s must be >= 1, got " + s);
        this.name = name;
        this.hasher = new KmerHasher(k, seed);
        this.s = s;
    }

    public SketchBuilder(String name, int k, int s) {
        this(name, k, s, KmerHasher.DEFAULT_SEED);
    }

    /** add one canonical k-mer, given as 2-bit code (A=0,C=1,G=2,T=3) */
    public void addKmer(long canonicalCode) {
        addHash(hasher.hash(canonicalCode));
    }

    /** add one canonical k-mer, given as text */
    public void addKmer(CharSequence canonicalKmer) {
        addHash(hasher.hash(canonicalKmer));
    }

    /**
     * The core of Algorithm 14.1:
     * if |Q| < s or h < max(Q): if h not in Q: add h; if |Q| > s: remove max(Q)
     */
    public void addHash(long h) {
        if (q.size() == s && Long.compareUnsigned(h, maxInQ) >= 0)
            return; // fast path: h is not among the s smallest seen so far
        if (q.add(h)) { // add returns false if h is already in Q (distinct values only)
            if (q.size() > s)
                q.pollLast(); // remove the largest value
            maxInQ = q.last();
        }
    }

    /**
     * add all canonical k-mers of one sequence, using Part 1 (Kmers.forEachCanonicalKmer).
     * Call it once per sequence: k-mers never span two sequences.
     */
    public void addSequence(String sequence) {
        Kmers.forEachCanonicalKmer(sequence, hasher.getK(), this::addKmer);
    }

    /** the sketch of one sequence */
    public static Sketch fromSequence(String name, String sequence, int k, int s) {
        var builder = new SketchBuilder(name, k, s);
        builder.addSequence(sequence);
        return builder.build();
    }

    /**
     * the sketch of one genome given as several FASTA records (e.g. chromosome and plasmids):
     * one sketch over all records, as Mash does for a multi-record file
     */
    public static Sketch fromRecords(String name, List<FastaRecord> records, int k, int s) {
        var builder = new SketchBuilder(name, k, s);
        for (var record : records)
            builder.addSequence(record.getSequence());
        return builder.build();
    }

    /** number of hash values currently held (at most s) */
    public int size() {
        return q.size();
    }

    public Sketch build() {
        var hashes = new long[q.size()];
        var i = 0;
        for (long h : q)
            hashes[i++] = h; // TreeSet iterates in ascending (unsigned) order
        return new Sketch(name, hasher.getK(), s, hasher.getSeed(), hashes);
    }
}