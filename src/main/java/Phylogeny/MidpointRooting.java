package Phylogeny;

import Phylogeny.NJ.NJNode;
import java.util.ArrayDeque;
import java.util.Deque;
import java.util.HashMap;
import java.util.Map;

/** roots an unrooted tree by searching its midpoint
 * @author Elias Riedling
 */
public class MidpointRooting {

    //distance margin under which two nodes are not differentiable
    private static final double EPS = 1e-9;

    /** Result of one traversal from a source node. */
    private static class Traversal {
        final Map<Node, Double> dist = new HashMap<>();
        final Map<Node, Node> parent = new HashMap<>();
        Node farthestLeaf;
    }

    /**
     * @return the midpoint root of the NJ-tree containing {@code anyNode}.
     * May insert a new internal node by splitting an edge.
     */
    public static Node midpointRoot(NJNode anyNode) {
        if (anyNode == null || anyNode.getEdges().isEmpty()) {//safeguards
            return anyNode;
        }
        // Pass 1: find one end of the diameter
        Traversal t0 = traverse(anyNode);
        Node a = t0.farthestLeaf;

        // Pass 2: find the other end, keep parent pointers for the walk back
        Traversal tA = traverse(a);
        Node b = tA.farthestLeaf;
        double diameter = tA.dist.get(b);
        double half = diameter / 2.0;

        if (diameter <= EPS) { // if diameter is ~0
            return anyNode;
        }

        // Walk from b toward a until the edge containing the midpoint is found
        Node u = locateMidpointEdge(b, tA, half);   // u is the far side (from a)
        Node v = tA.parent.get(u);                  // v is the a-side

        // Distance from v to the midpoint, measured along the a -> b path
        double distVToMid = half - tA.dist.get(v);

        return placeRoot(u, v, distVToMid);
    }

    /**
     * Iterative traversal from source. Fills distances and parents and
     * tracks the farthest leaf.
     */
    private static Traversal traverse(Node source) {
        Traversal t = new Traversal();
        Deque<Node> stack = new ArrayDeque<>();

        t.parent.put(source, null);
        t.dist.put(source, 0.0);
        stack.push(source);
        while (!stack.isEmpty()) {
            Node x = stack.pop();
            for (var edge : x.getEdges()) {
                if (t.parent.containsKey(edge.getTarget())) {
                    continue;
                } else {
                    t.parent.put(edge.getTarget(), x);
                    t.dist.put(edge.getTarget(), t.dist.get(x)+edge.getLength());
                    stack.push(edge.getTarget());
                }
            }
            if (x.isLeaf() && (t.farthestLeaf == null || t.dist.get(x) > t.dist.get(t.farthestLeaf))) {
                t.farthestLeaf = x;
            }
        }
        return t;
    }

    /**
     * Walks from b toward the diameter's other end and returns the node u
     * such that dist[u] > {@code half} >= dist[parent(u)]
     */
    private static Node locateMidpointEdge(Node b, Traversal tA, double half) {
        Node u = b;
        while (half < tA.dist.get(tA.parent.get(u))) {
            u = tA.parent.get(u);
        }
        return u;
    }

    /**
     * Places the root on the edge (u, v), {@code distVToMid} away from v.
     * Reuses u or v if the midpoint coincides with a node (within {@code EPS}),
     * otherwise splits the edge with a new internal node.
     */
    private static Node placeRoot(Node u, Node v, double distVToMid) {
        double w = getEdgeLength(u, v);
        double distUToMid = w - distVToMid;

        //guards against two almost-overlapping nodes
        if (distVToMid <= EPS) {
            return v;
        } else if (distUToMid <= EPS) {
            return u;
        }

        Node.disconnect(u, v);
        Node root = new NJNode(null);
        Node.connect(root, v, distVToMid);
        Node.connect(root, u, distUToMid);

        return root;
    }

    /** Length of the edge between a and b. */
    private static double getEdgeLength(Node a, Node b) {
        for (var edge : a.getEdges()) {
            if (edge.getTarget() == b) return edge.getLength();
        }
        throw new IllegalStateException("Nodes are not adjacent");
    }
}
