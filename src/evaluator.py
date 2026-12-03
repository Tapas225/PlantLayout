"""Full-recomputation energy evaluator (reference for tests and checks)."""

from __future__ import annotations

from dataclasses import dataclass

from .rules import Layout, RuleContext, energy


@dataclass
class EnergyEvaluator:
    """Score layouts by full recomputation with ``rules.energy``.

    The optimizers use the incremental ``state.LayoutState``; this class is
    the slow, simple reference used to verify it.
    """

    context: RuleContext

    def score(self, layout: Layout) -> float:
        return energy(layout, self.context).weighted(self.context.weights)

    def delta(self, before: Layout, after: Layout) -> float:
        return self.score(after) - self.score(before)
