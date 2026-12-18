package PhylogenyTest;

import Input.FastaRecord;
import Phylogeny.Node;
import Phylogeny.UPGMA;
import org.junit.jupiter.api.Test;

import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.junit.jupiter.api.Assertions.*;

/**
 * @author Anthropic Claude Sonnet 5.5
 */
class UPGMATest {

    private static final double EPS = 1e-9;

    private final UPGMA upgma = new UPGMA();

    // ---------- helpers ----------

    /** Wraps names in FastaRecords; the sequence is a dummy, only the name matters here. */
    private static List<FastaRecord> taxa(String... names) {
        return Arrays.stream(names).map(n -> new FastaRecord(n, "")).toList();
    }

    /** Walks the tree from the root and records every labeled node (= leaf) and its distance from the root. */
    private static void collect(Node node, Node cameFrom, double depth,
                                Map<String, Node> leaves, Map<String, Double> depths) {
        if (node.getLabel() != null) {
            leaves.put(node.getLabel(), node);
            depths.put(node.getLabel(), depth);
        }
        for (Node.Edge e : node.getEdges()) {
            if (e.getTarget() == cameFrom) continue;
            collect(e.getTarget(), node, depth + e.getLength(), leaves, depths);
        }
    }

    private static Map<String, Node> leavesOf(Node root) {
        Map<String, Node> leaves = new HashMap<>();
        collect(root, null, 0.0, leaves, new HashMap<>());
        return leaves;
    }

    private static Map<String, Double> depthsOf(Node root) {
        Map<String, Double> depths = new HashMap<>();
        collect(root, null, 0.0, new HashMap<>(), depths);
        return depths;
    }

    /** A leaf has exactly one edge, and it leads to its parent. */
    private static Node parentOf(Node leaf) {
        return leaf.getEdges().get(0).getTarget();
    }

    // ---------- tests ----------

    @Test
    void singleTaxonReturnsTheLeaf() {
        Node root = upgma.buildTree(TestMatrices.of(new double[][]{{0}}), taxa("a"));

        assertEquals("a", root.getLabel());
        assertTrue(root.isLeaf());
    }

    @Test
    void twoTaxaAreJoinedAtHalfTheDistance() {
        double[][] m = {
                {0, 4},
                {4, 0}
        };

        Node root = upgma.buildTree(TestMatrices.of(m), taxa("a", "b"));

        assertEquals(2.0, ((UPGMA.UPGMANode) root).getHeight(), EPS);
        Map<String, Double> depths = depthsOf(root);
        assertEquals(2, depths.size());
        assertEquals(2.0, depths.get("a"), EPS);
        assertEquals(2.0, depths.get("b"), EPS);
    }

    @Test
    void threeTaxaClosestPairIsJoinedFirst() {
        double[][] m = {
                {0, 2, 4},
                {2, 0, 4},
                {4, 4, 0}
        };

        Node root = upgma.buildTree(TestMatrices.of(m), taxa("a", "b", "c"));
        Map<String, Node> leaves = leavesOf(root);
        Map<String, Double> depths = depthsOf(root);

        assertEquals(2.0, ((UPGMA.UPGMANode) root).getHeight(), EPS);
        assertSame(parentOf(leaves.get("a")), parentOf(leaves.get("b")), "a and b should be siblings");
        assertNotSame(parentOf(leaves.get("a")), parentOf(leaves.get("c")));
        assertEquals(1.0, ((UPGMA.UPGMANode) parentOf(leaves.get("a"))).getHeight(), EPS);
        assertEquals(1.0, depths.get("a") - 1.0, EPS); // a: 1 (to ab) + 1 (to root) = 2
        assertEquals(2.0, depths.get("a"), EPS);
        assertEquals(2.0, depths.get("c"), EPS);
    }

    @Test
    void fourTaxaUltrametricMatrixGivesExpectedHeights() {
        double[][] m = {
                {0, 2, 6, 6},
                {2, 0, 6, 6},
                {6, 6, 0, 4},
                {6, 6, 4, 0}
        };

        Node root = upgma.buildTree(TestMatrices.of(m), taxa("a", "b", "c", "d"));
        Map<String, Node> leaves = leavesOf(root);

        assertEquals(3.0, ((UPGMA.UPGMANode) root).getHeight(), EPS);
        assertSame(parentOf(leaves.get("a")), parentOf(leaves.get("b")));
        assertSame(parentOf(leaves.get("c")), parentOf(leaves.get("d")));
        assertEquals(1.0, ((UPGMA.UPGMANode) parentOf(leaves.get("a"))).getHeight(), EPS);
        assertEquals(2.0, ((UPGMA.UPGMANode) parentOf(leaves.get("c"))).getHeight(), EPS);
    }

    @Test
    void distanceUpdateIsWeightedBySizeOfClusters() {
        // After joining a,b (2) and then c with ab (d = 5):
        //   weighted (UPGMA):   d(abc,d) = (2*7 + 1*10) / 3 = 8   -> root height 4.0
        //   unweighted (WPGMA): d(abc,d) = (7 + 10) / 2   = 8.5 -> root height 4.25
        double[][] m = {
                {0, 2, 4, 6},
                {2, 0, 6, 8},
                {4, 6, 0, 10},
                {6, 8, 10, 0}
        };

        Node root = upgma.buildTree(TestMatrices.of(m), taxa("a", "b", "c", "d"));
        Map<String, Node> leaves = leavesOf(root);

        assertEquals(4.0, ((UPGMA.UPGMANode) root).getHeight(), EPS);

        Node ab = parentOf(leaves.get("a"));
        Node abc = parentOf(leaves.get("c"));
        assertSame(ab, parentOf(leaves.get("b")));
        assertEquals(1.0, ((UPGMA.UPGMANode) ab).getHeight(), EPS);
        assertEquals(2.5, ((UPGMA.UPGMANode) abc).getHeight(), EPS);
        assertEquals(3, ((UPGMA.UPGMANode) ab).getSize() + 1, "ab has size 2, abc has size 3");
        assertEquals(3, ((UPGMA.UPGMANode) abc).getSize());
    }

    @Test
    void allLeavesHaveTheSameDistanceFromTheRoot() {
        double[][] m = {
                {0, 2, 4, 6},
                {2, 0, 6, 8},
                {4, 6, 0, 10},
                {6, 8, 10, 0}
        };

        Node root = upgma.buildTree(TestMatrices.of(m), taxa("a", "b", "c", "d"));
        Map<String, Double> depths = depthsOf(root);

        assertEquals(4, depths.size());
        double rootHeight = ((UPGMA.UPGMANode) root).getHeight();
        for (Map.Entry<String, Double> entry : depths.entrySet()) {
            assertEquals(rootHeight, entry.getValue(), EPS, "leaf " + entry.getKey());
        }
    }

    @Test
    void everyTaxonAppearsExactlyOnce() {
        double[][] m = {
                {0, 2, 4, 6, 6},
                {2, 0, 4, 6, 6},
                {4, 4, 0, 6, 6},
                {6, 6, 6, 0, 2},
                {6, 6, 6, 2, 0}
        };
        List<FastaRecord> records = taxa("a", "b", "c", "d", "e");

        Node root = upgma.buildTree(TestMatrices.of(m), records);

        assertEquals(Set.of("a", "b", "c", "d", "e"), leavesOf(root).keySet());
        assertEquals(5, depthsOf(root).size());
    }

    @Test
    void inputMatrixIsNotModified() {
        double[][] m = {
                {0, 2, 4, 6},
                {2, 0, 6, 8},
                {4, 6, 0, 10},
                {6, 8, 10, 0}
        };
        var flat = TestMatrices.of(m);
        double[][] before = TestMatrices.toArray(flat);

        upgma.buildTree(flat, taxa("a", "b", "c", "d"));

        assertTrue(Arrays.deepEquals(before, TestMatrices.toArray(flat)));
    }

    @Test
    void rowOrderOfTaxaIsRespected() {
        // same data as threeTaxaClosestPairIsJoinedFirst, but with the closest pair at rows 1 and 2
        double[][] m = {
                {0, 4, 4},
                {4, 0, 2},
                {4, 2, 0}
        };

        Node root = upgma.buildTree(TestMatrices.of(m), taxa("c", "a", "b"));
        Map<String, Node> leaves = leavesOf(root);

        assertSame(parentOf(leaves.get("a")), parentOf(leaves.get("b")));
        assertNotSame(parentOf(leaves.get("a")), parentOf(leaves.get("c")));
    }
}