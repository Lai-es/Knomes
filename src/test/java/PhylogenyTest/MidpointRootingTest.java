package PhylogenyTest;

import Phylogeny.MidpointRooting;
import Phylogeny.NJ.NJNode;
import Phylogeny.Node;
import org.junit.jupiter.api.Test;

import java.util.*;

import static org.junit.jupiter.api.Assertions.*;

/**
 * @author Anthropic Claude Sonnet 5.5
 */
class MidpointRootingTest {

    private static final double DELTA = 1e-9;

    // ------------------------------------------------------------------
    // Helpers (independent of MidpointRooting's private code on purpose)
    // ------------------------------------------------------------------

    private static NJNode leaf(String label) {
        return new NJNode(label);
    }

    private static NJNode internal() {
        return new NJNode(null);
    }

    /** Distances from source to every node in its tree. */
    private static Map<Node, Double> distancesFrom(Node source) {
        Map<Node, Double> dist = new HashMap<>();
        Deque<Node> stack = new ArrayDeque<>();
        dist.put(source, 0.0);
        stack.push(source);
        while (!stack.isEmpty()) {
            Node x = stack.pop();
            for (Node.Edge e : x.getEdges()) {
                if (!dist.containsKey(e.getTarget())) {
                    dist.put(e.getTarget(), dist.get(x) + e.getLength());
                    stack.push(e.getTarget());
                }
            }
        }
        return dist;
    }

    private static int countNodes(Node any) {
        return distancesFrom(any).size();
    }

    /** Largest distance from root to any leaf. */
    private static double maxLeafDistance(Node root) {
        double max = 0;
        for (Map.Entry<Node, Double> entry : distancesFrom(root).entrySet()) {
            if (entry.getKey().isLeaf()) {
                max = Math.max(max, entry.getValue());
            }
        }
        return max;
    }

    /** Brute-force diameter: largest leaf-to-leaf distance. */
    private static double bruteForceDiameter(List<? extends Node> leaves) {
        double best = 0;
        for (Node l : leaves) {
            Map<Node, Double> dist = distancesFrom(l);
            for (Node other : leaves) {
                best = Math.max(best, dist.get(other));
            }
        }
        return best;
    }

    private static boolean adjacent(Node a, Node b) {
        for (Node.Edge e : a.getEdges()) {
            if (e.getTarget() == b) return true;
        }
        return false;
    }

    private static double edgeLength(Node a, Node b) {
        for (Node.Edge e : a.getEdges()) {
            if (e.getTarget() == b) return e.getLength();
        }
        throw new IllegalStateException("Nodes are not adjacent");
    }

    // ------------------------------------------------------------------
    // Degenerate inputs
    // ------------------------------------------------------------------

    @Test
    void nullInput_returnsNull() {
        assertNull(MidpointRooting.midpointRoot(null));
    }

    @Test
    void singleNode_returnsItself() {
        NJNode a = leaf("A");
        assertSame(a, MidpointRooting.midpointRoot(a));
        assertEquals(1, countNodes(a));
    }

    @Test
    void zeroLengthTree_returnsInputAndStaysUnchanged() {
        NJNode a = leaf("A");
        NJNode b = leaf("B");
        Node.connect(a, b, 0.0);

        assertSame(a, MidpointRooting.midpointRoot(a));
        assertEquals(2, countNodes(a));
        assertTrue(adjacent(a, b));
    }

    // ------------------------------------------------------------------
    // Hand-built trees
    // ------------------------------------------------------------------

    @Test
    void twoNodes_rootSplitsEdgeInHalf() {
        NJNode a = leaf("A");
        NJNode b = leaf("B");
        Node.connect(a, b, 4.0);

        Node root = MidpointRooting.midpointRoot(a);

        assertNotSame(a, root);
        assertNotSame(b, root);
        assertEquals(3, countNodes(a));
        assertFalse(adjacent(a, b), "old edge must be removed");
        assertEquals(2, root.getEdges().size());

        Map<Node, Double> d = distancesFrom(root);
        assertEquals(2.0, d.get(a), DELTA);
        assertEquals(2.0, d.get(b), DELTA);
    }

    @Test
    void path_midpointExactlyOnNode_reusesThatNode() {
        // A -3- X -3- B : midpoint is X
        NJNode a = leaf("A");
        NJNode x = internal();
        NJNode b = leaf("B");
        Node.connect(a, x, 3.0);
        Node.connect(x, b, 3.0);

        // result must not depend on where we start
        for (NJNode start : List.of(a, b)) {
            Node root = MidpointRooting.midpointRoot(start);
            assertSame(x, root);
            assertEquals(3, countNodes(a), "no node may be inserted");
            assertEquals(3.0, edgeLength(a, x), DELTA);
            assertEquals(3.0, edgeLength(x, b), DELTA);
        }
    }

    @Test
    void path_midpointInsideEdge_splitsThatEdge() {
        // A -3- X -2- Y -4- B : D = 9, midpoint 4.5 from A -> on edge X-Y
        NJNode a = leaf("A");
        NJNode x = internal();
        NJNode y = internal();
        NJNode b = leaf("B");
        Node.connect(a, x, 3.0);
        Node.connect(x, y, 2.0);
        Node.connect(y, b, 4.0);

        Node root = MidpointRooting.midpointRoot(a);

        List<Node> originals = List.of(a, x, y, b);
        assertFalse(originals.contains(root), "a new node must be created");
        assertEquals(5, countNodes(a));
        assertFalse(adjacent(x, y), "old edge must be removed");
        assertEquals(2, root.getEdges().size());

        assertEquals(1.5, edgeLength(root, x), DELTA);
        assertEquals(0.5, edgeLength(root, y), DELTA);

        Map<Node, Double> d = distancesFrom(root);
        assertEquals(4.5, d.get(a), DELTA);
        assertEquals(4.5, d.get(b), DELTA);
    }

    @Test
    void star_midpointLiesOnLongestEdge() {
        // center C with leaves at 1, 2, 5 : D = 7 (L2 to L3), half = 3.5
        NJNode c = internal();
        NJNode l1 = leaf("L1");
        NJNode l2 = leaf("L2");
        NJNode l3 = leaf("L3");
        Node.connect(c, l1, 1.0);
        Node.connect(c, l2, 2.0);
        Node.connect(c, l3, 5.0);

        Node root = MidpointRooting.midpointRoot(l1);

        assertEquals(5, countNodes(c));
        assertEquals(2, root.getEdges().size());
        assertEquals(1.5, edgeLength(root, c), DELTA);
        assertEquals(3.5, edgeLength(root, l3), DELTA);

        Map<Node, Double> d = distancesFrom(root);
        assertEquals(3.5, d.get(l3), DELTA);
        assertEquals(3.5, d.get(l2), DELTA);
        assertEquals(2.5, d.get(l1), DELTA);
        assertEquals(3.5, maxLeafDistance(root), DELTA);
    }

    @Test
    void fourLeaves_midpointOnInternalNode_usesNJConstructors() {
        // ((A:1,B:2) n1 -2- (C:4,D:1) n2) : D = 8 (B to C), midpoint at n2
        NJNode a = leaf("A");
        NJNode b = leaf("B");
        NJNode c = leaf("C");
        NJNode d = leaf("D");
        NJNode n1 = new NJNode(a, b, 1.0, 2.0);
        NJNode n2 = new NJNode(c, d, 4.0, 1.0);
        Node.connect(n1, n2, 2.0);

        for (NJNode start : List.of(a, b, c, d, n1, n2)) {
            Node root = MidpointRooting.midpointRoot(start);
            assertSame(n2, root, "start = " + start.getLabel());
            assertEquals(6, countNodes(a));
        }
    }

    // ------------------------------------------------------------------
    // Property test on random trees
    // ------------------------------------------------------------------

    @Test
    void randomTrees_rootIsTheCenter_andCallIsIdempotent() {
        Random rnd = new Random(42);

        for (int trial = 0; trial < 200; trial++) {
            List<NJNode> leaves = new ArrayList<>();
            List<Node[]> edges = new ArrayList<>();

            NJNode first = leaf("L0");
            NJNode second = leaf("L1");
            Node.connect(first, second, 0.1 + rnd.nextDouble() * 10);
            leaves.add(first);
            leaves.add(second);
            edges.add(new Node[]{first, second});

            int n = 3 + rnd.nextInt(30);
            for (int k = 2; k < n; k++) {
                // subdivide a random edge and hang a new leaf off the new node
                int idx = rnd.nextInt(edges.size());
                Node p = edges.get(idx)[0];
                Node q = edges.get(idx)[1];
                double w = edgeLength(p, q);
                double split = w * (0.1 + 0.8 * rnd.nextDouble());

                NJNode mid = internal();
                NJNode newLeaf = leaf("L" + k);
                Node.disconnect(p, q);
                Node.connect(p, mid, split);
                Node.connect(mid, q, w - split);
                Node.connect(mid, newLeaf, 0.1 + rnd.nextDouble() * 10);

                edges.set(idx, new Node[]{p, mid});
                edges.add(new Node[]{mid, q});
                edges.add(new Node[]{mid, newLeaf});
                leaves.add(newLeaf);
            }

            int nodesBefore = countNodes(first);
            double diameter = bruteForceDiameter(leaves);

            NJNode start = leaves.get(rnd.nextInt(leaves.size()));
            Node root = MidpointRooting.midpointRoot(start);

            // the center is the unique point whose farthest leaf is D/2 away
            assertEquals(diameter / 2.0, maxLeafDistance(root), 1e-7, "trial " + trial);

            int nodesAfter = countNodes(first);
            assertTrue(nodesAfter == nodesBefore || nodesAfter == nodesBefore + 1,
                    "at most one node may be inserted, trial " + trial);

            // second call from a different leaf must find the same root
            NJNode otherStart = leaves.get(rnd.nextInt(leaves.size()));
            assertSame(root, MidpointRooting.midpointRoot(otherStart), "trial " + trial);
            assertEquals(nodesAfter, countNodes(first), "trial " + trial);
        }
    }
}
