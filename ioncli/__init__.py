"""IonCLI exploratory, three-dimensional self-diffusion analysis."""

VERSION = "0.2.0"


class Issue(Exception):
    def __init__(self, reason, status="error", **details):
        super().__init__(reason)
        self.result = dict(status=status, reason=reason, D_cm2_s=None, **details)


def need(reason, **details):
    raise Issue(reason, "needs_input", **details)
