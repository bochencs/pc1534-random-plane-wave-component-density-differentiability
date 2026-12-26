"""Exact finite checks of the graph and linear algebra identities in PROOF-1534.

Run with python3 -I -B check_1534.py. No numerical claim about percolation is made.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import factorial


def components(vertex_count, edges, signs):
    labels = list(range(vertex_count))
    for (u, v), sign in zip(edges, signs):
        if sign == -1:
            source, dest = labels[u], labels[v]
            labels = [dest if x == source else x for x in labels]
    return labels


def graph_checks():
    vertex_count = 3
    cases = 0
    edge_choices = list(combinations_with_replacement(range(vertex_count), 2))
    for edges in combinations_with_replacement(edge_choices, 4):
        for mask in range(1 << vertex_count):
            terminals = {i for i in range(vertex_count) if mask >> i & 1}
            score_sum = 0
            drops = 0
            for signs in product([-1, 1], repeat=len(edges)):
                labels = components(vertex_count, edges, signs)
                marked = sorted({labels[v] for v in terminals})
                contacts = [{labels[u], labels[v]} & set(marked) for u, v in edges]
                score = sum(s * len(c) for s, c in zip(signs, contacts))
                full = sum(s for s, c in zip(signs, contacts) if c)
                red_sum = 0
                for red_mask in range(1 << len(marked)):
                    red = {v for i, v in enumerate(marked) if red_mask >> i & 1}
                    red_sum += sum(s for s, c in zip(signs, contacts) if c & red)
                assert score == 4 * F(red_sum, 1 << len(marked)) - full
                score_sum += score
                for i, (u, v) in enumerate(edges):
                    if signs[i] == -1:
                        continue
                    changed = list(signs)
                    changed[i] = -1
                    joined = components(vertex_count, edges, changed)
                    after = {joined[u], joined[v]} & {joined[w] for w in terminals}
                    assert len(contacts[i]) - len(after) == (len(contacts[i]) == 2)
                    drops += len(contacts[i]) - len(after)
                cases += 1
            assert score_sum == drops
    print(f"Graph color identity and switch jumps: {cases} exact configurations")


def inverse(matrix):
    n = len(matrix)
    rows = [list(map(F, row)) + [F(i == j) for j in range(n)] for i, row in enumerate(matrix)]
    for i in range(n):
        pivot = next(k for k in range(i, n) if rows[k][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [v / rows[i][i] for v in rows[i]]
        for j in range(n):
            if i != j:
                rows[j] = [v - rows[j][i] * w for v, w in zip(rows[j], rows[i])]
    return [row[n:] for row in rows]


def jet_check():
    # Powers of cos(theta),sin(theta) in the separated real even/odd coordinates.
    monomials = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (3, 0)]
    def moment(i, j):
        if i % 2 or j % 2:
            return F(0)
        return F(factorial(i) * factorial(j),
                 2**(i+j) * factorial(i//2) * factorial(j//2) * factorial((i+j)//2))
    covariance = [[moment(i+k, j+l) for k,l in monomials] for i,j in monomials]
    precision = inverse(covariance)
    for i,j in product(range(6), repeat=2):
        assert sum(covariance[i][k]*precision[k][j] for k in range(6)) == (i==j)
    print("Normalized two-point limiting jet: nonsingular 6-by-6 circle Gram matrix")


def frame_checks():
    # Rational unit vectors, including collinear and repeated directions.
    vectors = [(F(1),F(0)), (F(0),F(1)), (F(3,5),F(4,5)), (F(5,13),F(-12,13)),
               (F(1),F(0)), (F(9999,10001),F(200,10001))]
    indices = range(len(vectors))
    assert all(x*x+y*y == 1 for x,y in vectors)
    def inner(i, matrix, j):
        return sum(vectors[i][u]*matrix[u][v]*vectors[j][v] for u,v in product(range(2),repeat=2))
    identity = [[1,0],[0,1]]
    squared = [[inner(i,identity,j)**2 for j in indices] for i in indices]
    samples = 0
    for varying in product([F(1,1000),F(1),F(7),F(10**8)], repeat=3):
        m = [F(1,2), F(1), F(2), *varying]
        def resolvent(skip):
            return inverse([[F(u==v) + sum(m[i]*vectors[i][u]*vectors[i][v]
                                for i in indices if i not in skip)
                             for v in range(2)] for u in range(2)])
        omit = [resolvent([i]) for i in indices]
        d = [inner(i,omit[i],i) for i in indices]
        G = [sum(m[j]*squared[i][j] for j in indices if i!=j) for i in indices]
        probes = [i for i in indices if F(1,2) <= m[i] <= 2]
        for i in indices:
            assert 1/(1+G[i]) <= d[i] <= 1
            row = sum(inner(i,omit[x],x)**2 for x in probes if x!=i)
            assert row <= 18*min(d[i],G[i])/(1+m[i]*d[i])**2
        for derivative in ([1, -2, 3, -4, 5, -6], [p**2 for p in m]):
            total = F()
            for x in probes:
                y_list = [i for i in indices if i != x]
                coeff = {i:derivative[i]*inner(i,omit[x],x) for i in y_list}
                trace = sum(coeff[i]*coeff[j]*inner(i,omit[x],j)**2
                            for i,j in product(y_list,repeat=2))
                schur = sum(coeff[i]**2 * (inner(i,omit[x],i)**2 +
                            sum(m[j]*inner(i,omit[x],j)**2/m[i] for j in y_list if i!=j))
                            for i in y_list)
                assert 0 <= trace <= schur
                total += trace
            terms = [derivative[i]**2 * (d[i]**2+d[i]/m[i]) * min(d[i],G[i])
                     / (1+m[i]*d[i])**4 for i in indices]
            assert total <= 162 * sum(terms)
            for i in indices:
                divisor = m[i]**4 if m[i]>=1 else m[i]
                assert terms[i] <= 4*derivative[i]**2*G[i]/divisor
            samples += 1
    print(f"Frame, inverse and trace bounds: {samples} exact rational cases")


if __name__ == "__main__":
    graph_checks()
    jet_check()
    frame_checks()
