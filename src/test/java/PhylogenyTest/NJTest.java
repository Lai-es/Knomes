package PhylogenyTest;

import Input.FastaRecord;
import Phylogeny.NJ;
import Phylogeny.Node;
import Phylogeny.AgglomerativeTreeBuilder;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.junit.jupiter.api.Assertions.*;

/**
 * @author Anthropic Claude Sonnet 5.5
 */
class NJTest {

    private static final double EPS = 1e-9;

    // Additive 4-taxon tree: a:2, b:3 at u; c:3, d:5 at v; u-v = 3
    private static final double[][] FOUR = {
            {0, 5, 8, 10},
            {5, 0, 9, 11},
            {8, 9, 0, 8},
            {10, 11, 8, 0}
    };

    // Additive 5-taxon caterpillar: u(a:1, b:2) -2- v(c:3) -3- w(d:1, e:4)
    private static final double[][] FIVE = {
            {0, 3, 6, 7, 10},
            {3, 0, 7, 8, 11},
            {6, 7, 0, 7, 10},
            {7, 8, 7, 0, 5},
            {10, 11, 10, 5, 0}
    };

    // ---------- helpers ----------

    private static List<FastaRecord> taxa(String... names) {
        var list = new ArrayList<FastaRecord>();
        for (String name : names) {
            list.add(new FastaRecord(name, ""));
        }
        return list;
    }

    private static Node build(boolean rooted, double[][] m, List<FastaRecord> names) {
        return new NJ(rooted).buildTree(m, names);
    }

    /** Finds every labeled node (= leaf) reachable from the start node. */
    private static Map<String, Node> leavesOf(Node start) {
        Map<String, Node> leaves = new HashMap<>();
        collectLeaves(start, null, leaves);
        return leaves;
    }

    private static void collectLeaves(Node node, Node cameFrom, Map<String, Node> out) {
        if (node.getLabel() != null) out.put(node.getLabel(), node);
        for (Node.Edge e : node.getEdges()) {
            if (e.getTarget() == cameFrom) continue;
            collectLeaves(e.getTarget(), node, out);
        }
    }

    /** Path length from start to every labeled node. */
    private static Map<String, Double> distancesFrom(Node start) {
        Map<String, Double> out = new HashMap<>();
        walk(start, null, 0.0, out);
        return out;
    }

    private static void walk(Node node, Node cameFrom, double dist, Map<String, Double> out) {
        if (node.getLabel() != null) out.put(node.getLabel(), dist);
        for (Node.Edge e : node.getEdges()) {
            if (e.getTarget() == cameFrom) continue;
            walk(e.getTarget(), node, dist + e.getLength(), out);
        }
    }

    /** Every pairwise leaf-to-leaf path length must equal the input matrix entry. */
    private static void assertDistancesMatch(Node root, double[][] m, List<FastaRecord> records) {
        List<String> names = records.stream().map(FastaRecord::getName).toList();
        Map<String, Node> leaves = leavesOf(root);
        assertEquals(new HashSet<>(names), leaves.keySet());
        for (int i = 0; i < names.size(); i++) {
            Map<String, Double> d = distancesFrom(leaves.get(names.get(i)));
            for (int j = 0; j < names.size(); j++) {
                assertEquals(m[i][j], d.get(names.get(j)), EPS,
                        "distance " + names.get(i) + "-" + names.get(j));
            }
        }
    }

    private static Node parentOf(Node leaf) {
        return leaf.getEdges().get(0).getTarget();
    }

    private static double leafEdge(Node leaf) {
        return leaf.getEdges().get(0).getLength();
    }

    private static double[][] deepCopy(double[][] m) {
        return Arrays.stream(m).map(double[]::clone).toArray(double[][]::new);
    }

    // ---------- trivial sizes ----------

    @ParameterizedTest
    @ValueSource(booleans = {false, true})
    void singleTaxonReturnsTheLeaf(boolean rooted) {
        Node root = build(rooted, new double[][]{{0}}, taxa("a"));

        assertEquals("a", root.getLabel());
        assertTrue(root.isLeaf());
    }

    @Test
    void twoTaxaUnrootedAreJoinedByOneEdge() {
        double[][] m = {{0, 4}, {4, 0}};

        Node root = build(false, m, taxa("a", "b"));

        assertDistancesMatch(root, m, taxa("a", "b"));
    }

    @Test
    void twoTaxaRootedAreSplitInTheMiddle() {
        double[][] m = {{0, 4}, {4, 0}};

        Node root = build(true, m, taxa("a", "b"));
        Map<String, Double> depths = distancesFrom(root);

        assertNull(root.getLabel());
        assertEquals(2, root.getEdges().size());
        assertEquals(2.0, depths.get("a"), EPS);
        assertEquals(2.0, depths.get("b"), EPS);
    }

    // ---------- three taxa ----------

    @ParameterizedTest
    @ValueSource(booleans = {false, true})
    void threeTaxaReproduceTheDistances(boolean rooted) {
        // star tree with leaf edges a:1, b:2, c:3
        double[][] m = {
                {0, 3, 4},
                {3, 0, 5},
                {4, 5, 0}
        };

        assertDistancesMatch(build(rooted, m, taxa("a", "b", "c")), m, taxa("a", "b", "c"));
    }

    @Test
    void threeTaxaUnrootedGiveTheStarBranchLengths() {
        double[][] m = {
                {0, 3, 4},
                {3, 0, 5},
                {4, 5, 0}
        };

        Map<String, Node> leaves = leavesOf(build(false, m, taxa("a", "b", "c")));

        assertEquals(1.0, leafEdge(leaves.get("a")), EPS);
        assertEquals(2.0, leafEdge(leaves.get("b")), EPS);
        assertEquals(3.0, leafEdge(leaves.get("c")), EPS);
        assertSame(parentOf(leaves.get("a")), parentOf(leaves.get("c")), "all leaves hang off the same center");
    }

    @Test
    void threeTaxaRootedPlacesTheRootOnTheLongestPath() {
        // diameter is b-c = 5, midpoint 2.5 from b: 0.5 past the center on the way to c
        double[][] m = {
                {0, 3, 4},
                {3, 0, 5},
                {4, 5, 0}
        };

        Node root = build(true, m, taxa("a", "b", "c"));
        Map<String, Double> depths = distancesFrom(root);

        assertEquals(2.5, depths.get("b"), EPS);
        assertEquals(2.5, depths.get("c"), EPS);
        assertEquals(1.5, depths.get("a"), EPS);
        assertEquals(2, root.getEdges().size());
    }

    @Test
    void midpointOnAnExistingNodeBecomesTheRoot() {
        // star with a:2, b:2, c:1: the diameter a-b = 4 has its midpoint exactly at the center
        double[][] m = {
                {0, 4, 3},
                {4, 0, 3},
                {3, 3, 0}
        };

        Node root = build(true, m, taxa("a", "b", "c"));
        Map<String, Double> depths = distancesFrom(root);

        assertNull(root.getLabel());
        assertEquals(3, root.getEdges().size(), "the center itself is the root, no node is inserted");
        assertEquals(2.0, depths.get("a"), EPS);
        assertEquals(2.0, depths.get("b"), EPS);
        assertEquals(1.0, depths.get("c"), EPS);
    }

    // ---------- four taxa (additive) ----------

    @ParameterizedTest
    @ValueSource(booleans = {false, true})
    void fourTaxaReproduceTheDistances(boolean rooted) {
        assertDistancesMatch(build(rooted, FOUR, taxa("a", "b", "c", "d")), FOUR, taxa("a", "b", "c", "d"));
    }

    @ParameterizedTest
    @ValueSource(booleans = {false, true})
    void fourTaxaHaveTheExpectedTopologyAndLeafBranchLengths(boolean rooted) {
        Map<String, Node> leaves = leavesOf(build(rooted, FOUR, taxa("a", "b", "c", "d")));

        assertSame(parentOf(leaves.get("a")), parentOf(leaves.get("b")), "a and b should be siblings");
        assertSame(parentOf(leaves.get("c")), parentOf(leaves.get("d")), "c and d should be siblings");
        assertNotSame(parentOf(leaves.get("a")), parentOf(leaves.get("c")));

        assertEquals(2.0, leafEdge(leaves.get("a")), EPS);
        assertEquals(3.0, leafEdge(leaves.get("b")), EPS);
        assertEquals(3.0, leafEdge(leaves.get("c")), EPS);
        assertEquals(5.0, leafEdge(leaves.get("d")), EPS);
    }

    @Test
    void fourTaxaUnrootedHasTheInternalEdgeOfLengthThree() {
        Map<String, Node> leaves = leavesOf(build(false, FOUR, taxa("a", "b", "c", "d")));
        Node u = parentOf(leaves.get("a"));
        Node v = parentOf(leaves.get("c"));

        double internal = u.getEdges().stream()
                .filter(e -> e.getTarget() == v)
                .mapToDouble(Node.Edge::getLength)
                .findFirst()
                .orElseThrow(() -> new AssertionError("u and v are not connected"));

        assertEquals(3.0, internal, EPS);
    }

    @Test
    void fourTaxaRootedSplitsTheInternalEdgeAtTheMidpoint() {
        // diameter b-d = 11, midpoint 5.5 from b = 2.5 past u on the internal edge (length 3)
        Node root = build(true, FOUR, taxa("a", "b", "c", "d"));
        Map<String, Node> leaves = leavesOf(root);
        Node u = parentOf(leaves.get("a"));
        Node v = parentOf(leaves.get("c"));

        assertNull(root.getLabel());
        assertEquals(2, root.getEdges().size());

        Set<Node> neighbors = new HashSet<>();
        Map<Node, Double> lengthTo = new HashMap<>();
        for (Node.Edge e : root.getEdges()) {
            neighbors.add(e.getTarget());
            lengthTo.put(e.getTarget(), e.getLength());
        }
        assertEquals(Set.of(u, v), neighbors);
        assertEquals(2.5, lengthTo.get(u), EPS);
        assertEquals(0.5, lengthTo.get(v), EPS);
    }

    @Test
    void fourTaxaRootedPutsTheDiameterLeavesAtHalfTheDiameter() {
        Node root = build(true, FOUR, taxa("a", "b", "c", "d"));
        Map<String, Double> depths = distancesFrom(root);

        assertEquals(5.5, depths.get("b"), EPS);
        assertEquals(5.5, depths.get("d"), EPS);
        assertEquals(4.5, depths.get("a"), EPS);
        assertEquals(3.5, depths.get("c"), EPS);
    }

    // ---------- five taxa (additive) ----------

    @ParameterizedTest
    @ValueSource(booleans = {false, true})
    void fiveTaxaReproduceTheDistances(boolean rooted) {
        List<FastaRecord> records = taxa("a", "b", "c", "d", "e");

        assertDistancesMatch(build(rooted, FIVE, records), FIVE, records);
    }

    @Test
    void fiveTaxaRootedSatisfiesTheMidpointProperty() {
        // diameter b-e = 11: both end leaves at 5.5, every other leaf at most 5.5
        Node root = build(true, FIVE, taxa("a", "b", "c", "d", "e"));
        Map<String, Double> depths = distancesFrom(root);

        assertEquals(5.5, depths.get("b"), EPS);
        assertEquals(5.5, depths.get("e"), EPS);
        for (String other : new String[]{"a", "c", "d"}) {
            assertTrue(depths.get(other) <= 5.5 + EPS, other + " is farther from the root than the diameter leaves");
        }
    }

    @Test
    void taxaOrderDoesNotChangeTheDistances() {
        // same tree as FOUR with rows/columns permuted to the order c, a, d, b
        double[][] m = {
                {0, 8, 8, 9},
                {8, 0, 10, 5},
                {8, 10, 0, 11},
                {9, 5, 11, 0}
        };

        assertDistancesMatch(build(true, m, taxa("c", "a", "d", "b")), m, taxa("c", "a", "d", "b"));
    }

    // ---------- general properties ----------

    @ParameterizedTest
    @ValueSource(booleans = {false, true})
    void inputMatrixIsNotModified(boolean rooted) {
        double[][] before = deepCopy(FOUR);

        build(rooted, deepCopy(FOUR), taxa("a", "b", "c", "d"));
        double[][] passed = deepCopy(FOUR);
        build(rooted, passed, taxa("a", "b", "c", "d"));

        assertTrue(Arrays.deepEquals(before, passed));
    }

    @Test
    void rootedNewickHasThreeInternalNodesAndEveryLabelOnce() {
        String newick = AgglomerativeTreeBuilder.writeNewick(build(true, FOUR, taxa("a", "b", "c", "d")));

        assertTrue(newick.endsWith(";"), newick);
        assertEquals(3, newick.chars().filter(c -> c == '(').count(), newick); // root, u, v
        assertEquals(3, newick.chars().filter(c -> c == ')').count(), newick);
        for (char label : new char[]{'a', 'b', 'c', 'd'}) {
            assertEquals(1, newick.chars().filter(c -> c == label).count(), newick);
        }
    }

    // ---------- non-additive input, negative branch lengths are kept ----------

    // Triangle inequality violated: d(b,c) = 5 > d(a,b) + d(a,c) = 2.
    // Three points always fit a star exactly, so NJ reproduces the distances,
    // but leaf a needs a negative branch: (1 + 1 - 5) / 2 = -1.5
    private static final double[][] TRIANGLE_VIOLATION = {
            {0, 1, 1},
            {1, 0, 5},
            {1, 5, 0}
    };

    // Non-additive quartet (hand-computed NJ result):
    //   u(a:-0.75, c:1.75) --1.25-- v(b:1.25, d:0.75)
    // Resulting path lengths differ from the input:
    //   a-b 1.75 (input 1), a-d 1.25 (input 2), b-c 4.25 (input 5), c-d 3.75 (input 3);
    //   only a-c = 1 and b-d = 2 are reproduced.
    private static final double[][] NON_ADDITIVE_FOUR = {
            {0, 1, 1, 2},
            {1, 0, 5, 2},
            {1, 5, 0, 3},
            {2, 2, 3, 0}
    };

    /** Leaf-to-leaf path lengths in the order of the given names. */
    private static double[][] pairwise(Node root, List<FastaRecord> records) {
        List<String> names = records.stream().map(FastaRecord::getName).toList();
        Map<String, Node> leaves = leavesOf(root);
        double[][] result = new double[names.size()][names.size()];
        for (int i = 0; i < names.size(); i++) {
            Map<String, Double> d = distancesFrom(leaves.get(names.get(i)));
            for (int j = 0; j < names.size(); j++) {
                result[i][j] = d.get(names.get(j));
            }
        }
        return result;
    }

    @Test
    void triangleViolationUnrootedKeepsTheNegativeLeafBranch() {
        Map<String, Node> leaves = leavesOf(build(false, TRIANGLE_VIOLATION, taxa("a", "b", "c")));

        assertEquals(-1.5, leafEdge(leaves.get("a")), EPS, "negative length must not be clamped");
        assertEquals(2.5, leafEdge(leaves.get("b")), EPS);
        assertEquals(2.5, leafEdge(leaves.get("c")), EPS);
        assertSame(parentOf(leaves.get("a")), parentOf(leaves.get("b")), "all leaves hang off the same center");
        assertSame(parentOf(leaves.get("a")), parentOf(leaves.get("c")));
    }

    @ParameterizedTest
    @ValueSource(booleans = {false, true})
    void triangleViolationStillReproducesTheDistances(boolean rooted) {
        assertDistancesMatch(build(rooted, TRIANGLE_VIOLATION, taxa("a", "b", "c")),
                TRIANGLE_VIOLATION, taxa("a", "b", "c"));
    }

    @Test
    void triangleViolationRootedPutsTheRootOnTheCenter() {
        // diameter b-c = 5, midpoint 2.5 from b = exactly the center node
        Node root = build(true, TRIANGLE_VIOLATION, taxa("a", "b", "c"));
        Map<String, Double> depths = distancesFrom(root);

        assertNull(root.getLabel());
        assertEquals(3, root.getEdges().size());
        assertEquals(2.5, depths.get("b"), EPS);
        assertEquals(2.5, depths.get("c"), EPS);
        assertEquals(-1.5, depths.get("a"), EPS);
    }

    @ParameterizedTest
    @ValueSource(booleans = {false, true})
    void nonAdditiveFourTaxaKeepsNegativeBranchAndExpectedLengths(boolean rooted) {
        Map<String, Node> leaves = leavesOf(build(rooted, NON_ADDITIVE_FOUR, taxa("a", "b", "c", "d")));

        assertSame(parentOf(leaves.get("a")), parentOf(leaves.get("c")), "a and c should be siblings");
        assertSame(parentOf(leaves.get("b")), parentOf(leaves.get("d")), "b and d should be siblings");
        assertNotSame(parentOf(leaves.get("a")), parentOf(leaves.get("b")));

        assertEquals(-0.75, leafEdge(leaves.get("a")), EPS);
        assertEquals(1.75, leafEdge(leaves.get("c")), EPS);
        assertEquals(1.25, leafEdge(leaves.get("b")), EPS);
        assertEquals(0.75, leafEdge(leaves.get("d")), EPS);
    }

    @Test
    void nonAdditiveFourTaxaUnrootedHasTheExpectedPathLengths() {
        List<FastaRecord> records = taxa("a", "b", "c", "d");
        double[][] actual = pairwise(build(false, NON_ADDITIVE_FOUR, records), records);

        double[][] expected = {
                {0, 1.75, 1, 1.25},
                {1.75, 0, 4.25, 2},
                {1, 4.25, 0, 3.75},
                {1.25, 2, 3.75, 0}
        };
        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 4; j++) {
                assertEquals(expected[i][j], actual[i][j], EPS, records.get(i).getName() + "-" + records.get(j).getName());
            }
        }
    }

    @Test
    void nonAdditiveFourTaxaRootedSplitsTheInternalEdgeAtTheMidpoint() {
        // diameter b-c = 4.25, midpoint 2.125 from b:
        // 1.25 to v, then 0.875 into the internal edge (length 1.25), 0.375 left to u
        Node root = build(true, NON_ADDITIVE_FOUR, taxa("a", "b", "c", "d"));
        Map<String, Node> leaves = leavesOf(root);
        Node u = parentOf(leaves.get("a"));
        Node v = parentOf(leaves.get("b"));

        assertNull(root.getLabel());
        assertEquals(2, root.getEdges().size());

        Map<Node, Double> lengthTo = new HashMap<>();
        for (Node.Edge e : root.getEdges()) {
            lengthTo.put(e.getTarget(), e.getLength());
        }
        assertEquals(Set.of(u, v), lengthTo.keySet());
        assertEquals(0.375, lengthTo.get(u), EPS);
        assertEquals(0.875, lengthTo.get(v), EPS);

        Map<String, Double> depths = distancesFrom(root);
        assertEquals(2.125, depths.get("b"), EPS);
        assertEquals(2.125, depths.get("c"), EPS);
        assertEquals(-0.375, depths.get("a"), EPS);
        assertEquals(1.625, depths.get("d"), EPS);
    }

    @Test
    void rootingDoesNotChangeLeafToLeafDistancesOfNonAdditiveTrees() {
        List<FastaRecord> records = taxa("a", "b", "c", "d");

        double[][] unrooted = pairwise(build(false, NON_ADDITIVE_FOUR, records), records);
        double[][] rooted = pairwise(build(true, NON_ADDITIVE_FOUR, records), records);

        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 4; j++) {
                assertEquals(unrooted[i][j], rooted[i][j], EPS, records.get(i).getName() + "-" + records.get(j).getName());
            }
        }
    }

    @Test
    void negativeBranchLengthIsWrittenToNewick() {
        String newick = AgglomerativeTreeBuilder.writeNewick(build(false, TRIANGLE_VIOLATION, taxa("a", "b", "c")));

        assertTrue(newick.contains("a:-1.5000"), newick);
        assertTrue(newick.contains("b:2.5000"), newick);
        assertTrue(newick.contains("c:2.5000"), newick);
        assertTrue(newick.endsWith(";"), newick);
    }
}