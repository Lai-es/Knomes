package PhylogenyTest;

import IO.FastaRecord;
import Phylogeny.AgglomerativeTreeBuilder;
import Phylogeny.SLC;
import org.junit.jupiter.api.Test;

import java.util.*;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Collectors;

import Phylogeny.SLC.*;

import static org.junit.jupiter.api.Assertions.*;

/**
 * @author Anthropic Claude Sonnet 5.5
 */
class SLCTest {

    // distances are stored as float, so 1e-9 is below the rounding error of values like 0.02
    private static final double EPS = 1e-6;

    // ---------- helpers ----------

    /** Wraps labels in FastaRecords; the sequence is a dummy, only the name matters here. */
    private static List<FastaRecord> taxa(String... labels) {
        return Arrays.stream(labels)
                .map(label -> new FastaRecord(label, ""))
                .collect(Collectors.toList());
    }

    /** Collects all leaf labels below node, never walking back to the parent. */
    private static Set<String> leafLabels(SLCNode node, SLCNode parent) {
        Set<String> result = new HashSet<>();
        boolean hasChild = false;
        for (var edge : node.getEdges()) {
            SLCNode next = (SLCNode) edge.getTarget();
            if (next == parent) continue;
            hasChild = true;
            result.addAll(leafLabels(next, node));
        }
        if (!hasChild) {
            result.add(node.getLabel());
        }
        return result;
    }

    /** Distance (sum of edge lengths) from root to every leaf. */
    private static void leafDepths(SLCNode node, SLCNode parent, double depth, Map<String, Double> out) {
        boolean hasChild = false;
        for (var edge : node.getEdges()) {
            SLCNode next = (SLCNode) edge.getTarget();
            if (next == parent) continue;
            hasChild = true;
            leafDepths(next, node, depth + edge.getLength(), out);
        }
        if (!hasChild) {
            out.put(node.getLabel(), depth);
        }
    }

    /** Builds the full tree, cuts it, and returns the clusters as sets of labels. */
    private static Set<Set<String>> cluster(double[][] matrix, List<FastaRecord> labels) {
        SLC slc = new SLC(0.05);
        SLCNode root = (SLCNode) slc.buildTree(TestMatrices.of(matrix), labels);
        Set<Set<String>> partition = new HashSet<>();
        for (SLCNode c : slc.getClusters(root)) {
            partition.add(leafLabels(c, null));
        }
        return partition;
    }

    private static Set<String> set(String... labels) {
        return new HashSet<>(Arrays.asList(labels));
    }

    private static double[][] pair(double d) {
        return new double[][]{{0, d}, {d, 0}};
    }

    // ---------- full tree ----------

    @Test
    void buildTree_containsAllTaxaExactlyOnce() {
        double[][] m = {
                {0.0, 0.2, 0.5},
                {0.2, 0.0, 0.4},
                {0.5, 0.4, 0.0}};
        SLCNode root = (SLCNode) new SLC(0.05).buildTree(TestMatrices.of(m), taxa("A", "B", "C"));
        assertEquals(set("A", "B", "C"), leafLabels(root, null));
    }

    @Test
    void buildTree_isUltrametric() {
        double[][] m = {
                {0.0, 0.02, 0.04},
                {0.02, 0.0, 0.04},
                {0.04, 0.04, 0.0}};
        SLCNode root = (SLCNode) new SLC(0.05).buildTree(TestMatrices.of(m), taxa("A", "B", "C"));

        Map<String, Double> depths = new HashMap<>();
        leafDepths(root, null, 0.0, depths);

        // root sits at height 0.04 / 2 = 0.02, so every leaf is 0.02 away
        for (double d : depths.values()) {
            assertEquals(0.02, d, EPS);
        }
    }

    // ---------- clustering at the threshold (0.05) ----------

    @Test
    void twoSeparatedGroups() {
        double[][] m = {
                {0.0, 0.02, 0.5, 0.5},
                {0.02, 0.0, 0.5, 0.5},
                {0.5, 0.5, 0.0, 0.03},
                {0.5, 0.5, 0.03, 0.0}};
        assertEquals(Set.of(set("A", "B"), set("C", "D")),
                cluster(m, taxa("A", "B", "C", "D")));
    }

    @Test
    void chaining_singleLinkageMergesThroughIntermediatePoint() {
        // A-C is far (0.2), but A-B and B-C are both within the threshold
        double[][] m = {
                {0.0, 0.04, 0.2},
                {0.04, 0.0, 0.04},
                {0.2, 0.04, 0.0}};
        assertEquals(Set.of(set("A", "B", "C")),
                cluster(m, taxa("A", "B", "C")));
    }

    @Test
    void allFarApart_yieldsOnlySingletons() {
        double[][] m = {
                {0.0, 0.3, 0.4},
                {0.3, 0.0, 0.5},
                {0.4, 0.5, 0.0}};
        assertEquals(Set.of(set("A"), set("B"), set("C")),
                cluster(m, taxa("A", "B", "C")));
    }

    @Test
    void allWithinThreshold_yieldsOneCluster() {
        double[][] m = {
                {0.0, 0.01, 0.02},
                {0.01, 0.0, 0.03},
                {0.02, 0.03, 0.0}};
        assertEquals(Set.of(set("A", "B", "C")),
                cluster(m, taxa("A", "B", "C")));
    }

    @Test
    void distanceExactlyAtThreshold_isMerged() {
        assertEquals(Set.of(set("A", "B")), cluster(pair(0.05), taxa("A", "B")));
    }

    @Test
    void distanceJustAboveThreshold_isNotMerged() {
        assertEquals(Set.of(set("A"), set("B")), cluster(pair(0.0501), taxa("A", "B")));
    }

    @Test
    void singleTaxon_isItsOwnCluster() {
        assertEquals(Set.of(set("A")), cluster(new double[][]{{0.0}}, taxa("A")));
    }

    @Test
    void getClusters_handlesDeepTreesIteratively() {
        int depth = 12_000;
        SLCNode root = new SLCNode("leaf0");
        for (int i = 1; i <= depth; i++) {
            root = new SLCNode(root, new SLCNode("leaf" + i), 1.0);
        }

        List<SLCNode> clusters = new SLC(0.0).getClusters(root);

        assertEquals(depth + 1, clusters.size());
    }

    @Test
    void resultIsIndependentOfInputOrder() {
        double[][] m1 = {
                {0.0, 0.02, 0.5, 0.5},
                {0.02, 0.0, 0.5, 0.5},
                {0.5, 0.5, 0.0, 0.03},
                {0.5, 0.5, 0.03, 0.0}};
        // same data with order C, A, D, B
        double[][] m2 = {
                {0.0, 0.5, 0.03, 0.5},
                {0.5, 0.0, 0.5, 0.02},
                {0.03, 0.5, 0.0, 0.5},
                {0.5, 0.02, 0.5, 0.0}};
        assertEquals(cluster(m1, taxa("A", "B", "C", "D")),
                cluster(m2, taxa("C", "A", "D", "B")));
    }

    // ---------- cut result ----------

    @Test
    void clusters_areDisjointAndCoverAllTaxa() {
        double[][] m = {
                {0.0, 0.02, 0.5, 0.5, 0.9},
                {0.02, 0.0, 0.5, 0.5, 0.9},
                {0.5, 0.5, 0.0, 0.03, 0.9},
                {0.5, 0.5, 0.03, 0.0, 0.9},
                {0.9, 0.9, 0.9, 0.9, 0.0}};
        SLC slc = new SLC(0.05);
        SLCNode root = (SLCNode) slc.buildTree(TestMatrices.of(m), taxa("A", "B", "C", "D", "E"));

        List<String> allLeaves = new ArrayList<>();
        for (SLCNode c : slc.getClusters(root)) {
            allLeaves.addAll(leafLabels(c, null));
        }
        Collections.sort(allLeaves);
        assertEquals(List.of("A", "B", "C", "D", "E"), allLeaves); // no duplicates, none lost
    }

    @Test
    void clusters_areDetachedFromEachOther() {
        // regression test for the duplicate Newick output:
        // a cluster's subtree must not reach the other clusters
        double[][] m = {
                {0.0, 0.02, 0.5},
                {0.02, 0.0, 0.5},
                {0.5, 0.5, 0.0}};
        SLC slc = new SLC(0.05);
        SLCNode root = (SLCNode) slc.buildTree(TestMatrices.of(m), taxa("A", "B", "C"));

        for (SLCNode c : slc.getClusters(root)) {
            Set<String> reachable = leafLabels(c, null);
            assertTrue(reachable.equals(set("A", "B")) || reachable.equals(set("C")),
                    "cluster reaches foreign leaves: " + reachable);
        }
    }
    // - distanceThreshold in SLC is 0.05
    // - writeNewick prints branch lengths with 4 decimals, hence the 1e-4 tolerance
    private static final double TOL = 1e-4;
    private static final Pattern BRANCH = Pattern.compile(":(\\d+\\.\\d+)");

    // ---------- helpers ----------

    /** Builds the tree, cuts it (this detaches the clusters) and writes one Newick string per cluster. */
    private static List<String> newicks(double[][] matrix, List<FastaRecord> labels) {
        SLC slc = new SLC(0.05);
        SLCNode root = (SLCNode) slc.buildTree(TestMatrices.of(matrix), labels);
        List<String> result = new ArrayList<>();
        for (SLCNode c : slc.getClusters(root)) {
            result.add(AgglomerativeTreeBuilder.writeNewick(c));
        }
        return result;
    }

    /** Leaf labels of one Newick string. Branch lengths are removed first so digits in labels survive. */
    private static List<String> labelsOf(String newick) {
        String stripped = BRANCH.matcher(newick).replaceAll("");
        return Arrays.stream(stripped.split("[(),;]+"))
                .filter(s -> !s.isEmpty())
                .collect(Collectors.toList());
    }

    private static List<Double> branchLengthsOf(String newick) {
        List<Double> lengths = new ArrayList<>();
        Matcher m = BRANCH.matcher(newick);
        while (m.find()) {
            lengths.add(Double.parseDouble(m.group(1)));
        }
        Collections.sort(lengths);
        return lengths;
    }

    private static final double[][] TWO_GROUPS_AND_SINGLETON = {
            {0.0, 0.02, 0.5},
            {0.02, 0.0, 0.5},
            {0.5, 0.5, 0.0}};

    // ---------- tests ----------

    @Test
    void eachTaxonAppearsExactlyOnceAcrossAllStrings() {
        double[][] m = {
                {0.0, 0.02, 0.5, 0.5, 0.9},
                {0.02, 0.0, 0.5, 0.5, 0.9},
                {0.5, 0.5, 0.0, 0.03, 0.9},
                {0.5, 0.5, 0.03, 0.0, 0.9},
                {0.9, 0.9, 0.9, 0.9, 0.0}};
        List<String> strings = newicks(m, taxa("A", "B", "C", "D", "E"));

        List<String> all = new ArrayList<>();
        for (String s : strings) {
            all.addAll(labelsOf(s));
        }
        Collections.sort(all);
        assertEquals(List.of("A", "B", "C", "D", "E"), all); // no duplicates, none lost
    }

    @Test
    void oneStringPerCluster_eachWithExactlyOneSemicolon() {
        List<String> strings = newicks(TWO_GROUPS_AND_SINGLETON, taxa("A", "B", "C"));

        assertEquals(2, strings.size()); // {A,B} and {C}
        for (String s : strings) {
            assertTrue(s.endsWith(";"));
            assertEquals(1, s.chars().filter(ch -> ch == ';').count());
        }
    }

    @Test
    void noStringContainsLabelsOfAnotherCluster() {
        // regression test for the duplicated Newick output
        List<String> strings = newicks(TWO_GROUPS_AND_SINGLETON, taxa("A", "B", "C"));

        for (String s : strings) {
            Set<String> labels = new HashSet<>(labelsOf(s));
            assertTrue(labels.equals(Set.of("A", "B")) || labels.equals(Set.of("C")),
                    "foreign labels in: " + s);
        }
    }

    @Test
    void singleton_isWrittenAsPlainLabel() {
        List<String> strings = newicks(TWO_GROUPS_AND_SINGLETON, taxa("A", "B", "C"));

        assertTrue(strings.contains("C;"), "strings were: " + strings);
    }

    @Test
    void pair_hasTwoBranchesOfHalfTheDistance() {
        double[][] m = {{0.0, 0.02}, {0.02, 0.0}};
        List<String> strings = newicks(m, taxa("A", "B"));

        assertEquals(1, strings.size());
        List<Double> lengths = branchLengthsOf(strings.get(0));
        assertEquals(2, lengths.size());
        assertEquals(0.01, lengths.get(0), TOL);
        assertEquals(0.01, lengths.get(1), TOL);
    }

    @Test
    void nestedMerge_hasCorrectBranchLengths() {
        // A,B merge at 0.02 (height 0.01); C joins at 0.04 (height 0.02); all within the threshold
        double[][] m = {
                {0.0, 0.02, 0.04},
                {0.02, 0.0, 0.04},
                {0.04, 0.04, 0.0}};
        List<String> strings = newicks(m, taxa("A", "B", "C"));

        assertEquals(1, strings.size());
        List<Double> lengths = branchLengthsOf(strings.get(0)); // sorted ascending
        assertEquals(4, lengths.size());
        // A:0.01, B:0.01, (AB):0.01 and C:0.02
        assertEquals(0.01, lengths.get(0), TOL);
        assertEquals(0.01, lengths.get(1), TOL);
        assertEquals(0.01, lengths.get(2), TOL);
        assertEquals(0.02, lengths.get(3), TOL);
    }

    @Test
    void clusterRoot_hasNoBranchLengthToDiscardedParent() {
        List<String> strings = newicks(TWO_GROUPS_AND_SINGLETON, taxa("A", "B", "C"));

        for (String s : strings) {
            // a multi-leaf cluster must end with ");", not with ":0.xxxx;"
            if (labelsOf(s).size() > 1) {
                assertTrue(s.endsWith(");"), "unexpected root branch length: " + s);
            }
        }
    }

    @Test
    void labelsContainingDigits_areExtractedCorrectly() {
        double[][] m = {{0.0, 0.02}, {0.02, 0.0}};
        List<String> strings = newicks(m, taxa("Taxon1", "Taxon2"));

        assertEquals(1, strings.size());
        assertEquals(Set.of("Taxon1", "Taxon2"), new HashSet<>(labelsOf(strings.get(0))));
    }

    @Test
    void allFarApart_yieldsOneLabelOnlyStringPerTaxon() {
        double[][] m = {
                {0.0, 0.3, 0.4},
                {0.3, 0.0, 0.5},
                {0.4, 0.5, 0.0}};
        List<String> strings = newicks(m, taxa("A", "B", "C"));

        Collections.sort(strings);
        assertEquals(List.of("A;", "B;", "C;"), strings);
    }
}