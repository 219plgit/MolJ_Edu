"""Headless sequential assembly session using the existing engine's rules."""
from .engine import _Engine

class AssemblySession:
    def __init__(self, model, nucleus=None):
        self.model = model
        self.engine = _Engine(model.engine_model())
        self.nucleus = nucleus or model.nucleus or model.names[0]
        self.reset()

    def reset(self):
        self.order = [self.nucleus]

    def add(self, name):
        if name not in self.model.names or name in self.order:
            return False, 'Choose an unused piece.'
        reason = self.engine.invalid_reason(self.engine.mask(self.order + [name]))
        if reason:
            return False, reason
        self.order.append(name)
        return True, 'Complete complex!' if len(self.order) == len(self.model.names) else 'Allowed step.'

    def undo(self):
        if len(self.order) > 1:
            self.order.pop()
