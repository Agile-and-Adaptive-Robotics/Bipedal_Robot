"""Eliminate internal small-signal states, including recurrent paths and ion gates."""
from dataclasses import dataclass
from functools import cached_property
from math import prod

import numpy as np
import sympy as sy

s = sy.Symbol("s")


def _reachable(adj, seeds):
    seen = set(seeds)
    todo = list(seen)
    while todo:
        for i in adj[todo.pop()] - seen:
            seen.add(i)
            todo.append(i)
    return seen


@dataclass
class Linearization:
    network: object
    labels: list
    state: np.ndarray
    holding: np.ndarray
    mass: np.ndarray
    K: np.ndarray

    def transfer(self, source, target, drive="voltage"):
        return Transfer(self, self.network.index(source), self.network.index(target), drive)

    def check_jacobian(self):
        """Differentiate the nonlinear residual independently, avoiding synaptic corners."""
        syn = self.network.synapses
        steps = np.full(len(self.state), 1.e-5)
        for pre, _, g, low, high, _ in syn:
            i = int(pre)
            if g:
                steps[i] = min(steps[i], abs(self.state[i]-low)/3, abs(self.state[i]-high)/3)
        J = np.zeros_like(self.K)
        for j, eps in enumerate(steps):
            up, down = self.state.copy(), self.state.copy()
            up[j] += eps
            down[j] -= eps
            if up[j] == down[j]:
                raise ValueError("Operating voltage too close to a synaptic corner for differencing")
            J[:, j] = (self.network.balance(up)-self.network.balance(down))/(up[j]-down[j])
        np.testing.assert_allclose(J, -self.K, atol=2e-6, rtol=2e-6)
        return float(np.max(np.abs(J+self.K)))


class Transfer:
    """Single input, single voltage output. Laplace frequency is in inverse seconds."""

    def __init__(self, lin, i, j, drive):
        if drive not in ("voltage", "current"):
            raise ValueError("Drive must be 'voltage' or 'current'")
        self.lin, self.i, self.j, self.drive = lin, i, j, drive
        self.clamp = drive == "voltage"
        self.direct = int(self.clamp and i == j)
        n = len(lin.state)
        self.free = np.array([k for k in range(n) if not self.clamp or k != i], dtype=int)
        self.b = -lin.K[:, i].copy() if self.clamp else np.eye(1, n, i)[0]
        if self.clamp:
            self.b[i] = 0
        forward, reverse = [set() for _ in range(n)], [set() for _ in range(n)]
        for row, col in zip(*np.nonzero(lin.K)):
            if row != col and not (self.clamp and (row == i or col == i)):
                forward[col].add(int(row))
                reverse[row].add(int(col))
        # Only discard states that cannot convey an input perturbation to the readout.
        # All diagonal conductances were assembled BEFORE this pruning.
        self.active = sorted(_reachable(forward, np.flatnonzero(self.b).tolist())
                             & _reachable(reverse, [j]))
        self.values, self.definitions = {}, {}
        self.result = self._eliminate()

    def _symbol(self, name, value):
        x = sy.Symbol(name)
        self.values[x] = float(value)
        return x

    def _eliminate(self):
        """Scalar Schur complements in dependency order. Node -1 is the external input."""
        if not self.active:
            return sy.Integer(self.direct)
        k = self.lin.K
        diagonal, incoming = {}, {}
        n = len(self.lin.network.names)
        outgoing = {a: set() for a in self.active}
        for a in self.active:
            mass = self._symbol(f"C_{a}" if a < n else f"tau_{a}", self.lin.mass[a])
            diagonal[a] = mass*s + (self._symbol(f"G_{a}", k[a, a]) if a < n else 1)
            incoming[a] = {}
            for b in self.active:
                if b != a and k[a, b]:
                    incoming[a][b] = self._symbol(f"J_{a}_{b}", -k[a, b])
                    outgoing[b].add(a)
            if self.b[a]:
                incoming[a][-1] = (self._symbol(f"J_{a}_{self.i}", self.b[a])
                                    if self.clamp else sy.S.One)

        def define(value):
            name = sy.Symbol(f"p_{len(self.definitions)}")
            self.definitions[name] = value
            return name

        todo = set(self.active) - {self.j}
        while todo:
            a = min(todo, key=lambda x: (len(incoming[x])*len(outgoing[x]), x))
            todo.remove(a)
            for b in sorted(outgoing[a]):
                factor = define(incoming[b].pop(a)/diagonal[a])
                for c, coupling in incoming[a].items():
                    product = factor*coupling
                    if b == c:
                        diagonal[b] = define(diagonal[b] - product)
                    else:
                        incoming[b][c] = define(incoming[b].get(c, 0) + product)
                        if c != -1:
                            outgoing[c].add(b)
            for c in incoming[a]:
                if c != -1:
                    outgoing[c].remove(a)
        return incoming[self.j][-1]/diagonal[self.j]

    def symbolic(self):
        """A single SymPy expression in local coefficients. For large networks use definitions."""
        resolved = {}
        for key, expr in self.definitions.items():
            resolved[key] = expr.xreplace(resolved)
        return self.result.xreplace(resolved)

    @cached_property
    def _operations(self):
        """Compile the scalar expressions into arithmetic instructions once.

        Dense feedback can generate tens of thousands of short expressions.
        Avoid constructing a separate Python function for every elimination.
        """
        ops = []
        def emit(expr, key):
            if expr.is_Symbol:
                ops.append((key, None, (expr,)))
            elif expr.is_Number:
                ops.append((key, None, (float(expr),)))
            elif expr.is_Add or expr.is_Mul or expr.is_Pow:
                args = []
                for term in expr.args:
                    if term.is_Symbol:
                        args.append(term)
                    elif term.is_Number:
                        args.append(float(term))
                    else:
                        # A distinct object is needed for each nested subexpression.
                        token = object()
                        emit(term, token)
                        args.append(token)
                ops.append((key, sum if expr.is_Add else prod if expr.is_Mul else pow, args))
            else:
                raise TypeError(f"Unexpected symbolic operator: {expr.func}")
        for key, expr in [*self.definitions.items(), (None, self.result)]:
            emit(expr, key)
        return ops

    def evaluate(self, laplace, values=None):
        """Evaluate the compact symbolic expression in order without a matrix solve."""
        table = self.values.copy()
        if values:
            table.update(values)
        table[s] = complex(laplace)
        for key, func, args in self._operations:
            terms = [table.get(x, x) for x in args]
            if func is pow:
                table[key] = pow(*terms)
            elif func is None:
                table[key] = terms[0]
            else:
                table[key] = func(terms)
        return complex(table[None])

    def full(self, laplace):
        """Independent, unreduced voltage/current balance, including all hidden states."""
        Y = self.lin.K.astype(complex) + complex(laplace)*np.diag(self.lin.mass)
        rhs = np.zeros(len(Y))
        rhs[self.i] = 1
        if self.clamp:
            Y[self.i, :] = 0
            Y[self.i, self.i] = 1
        return np.linalg.solve(Y, rhs)[self.j]

    @cached_property
    def poles_full(self):
        free = self.free
        return np.linalg.eigvals(-self.lin.K[np.ix_(free, free)]/self.lin.mass[free, None])

    @cached_property
    def polynomial(self):
        """Return N(s), D(s) using exact arithmetic after normalizing to double A and b.

        The rank-one determinant lemma gives H=1-det(sI-A-b e_j^T)/det(sI-A).
        Use a single power of two to convert [A b] to integers before taking the determinants.
        """
        if not self.active:
            return sy.Poly(self.direct, s), sy.Poly(1, s)
        ix = self.active
        n = len(ix)
        # Normalizing in double precision first avoids multiplying unrelated
        # capacitance denominators together. Integer scaling is exact thereafter.
        A = -self.lin.K[np.ix_(ix, ix)]/self.lin.mass[ix, None]
        b = self.b[ix]/self.lin.mass[ix]
        coeff = np.column_stack((A, b))
        scale = max(float(t).as_integer_ratio()[1] for t in coeff.flat)
        def scaled(x):
            p, q = float(x).as_integer_ratio()
            return p*(scale//q)
        a = sy.MutableSparseMatrix(n, n, {(int(i), int(j)): scaled(A[i,j])
                                          for i, j in zip(*np.nonzero(A))})
        d = a.charpoly().all_coeffs()
        j = ix.index(self.j)
        for i, value in enumerate(b):
            a[i, j] += scaled(value)
        other = a.charpoly().all_coeffs()
        def poly(p):
            return sy.Poly.from_list([v*scale**(n-i) for i, v in enumerate(p)], s, domain=sy.ZZ)
        numerator = poly([x-y for x, y in zip(d, other)])
        denominator = poly(d)
        common = sy.gcd(numerator, denominator)
        return numerator.exquo(common), denominator.exquo(common)

    def rational(self, digits=15):
        """The same transfer with numerical coefficients, normalized to a monic denominator."""
        N, D = self.polynomial
        def norm(poly):
            return sum(sy.N(v/D.LC(), digits)*s**k for (k,), v in poly.terms())
        return norm(N)/norm(D)

