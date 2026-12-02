"""Stand-in for the slsdet python module, for tests on a machine without the
detector software. It only has the names the tools import; a detector to talk
to is in fakedetector.py."""
import enum
import sys
import types


class dacIndex(enum.Enum):
    VTH1 = 1
    VTH2 = 2
    VTH3 = 3
    VTRIM = 4
    TRIMBIT_SCAN = 5


class runStatus(enum.Enum):
    IDLE = 0
    RUNNING = 1


class detectorSettings(enum.Enum):
    STANDARD = 0
    FAST = 1
    HIGHGAIN = 2


class timingMode(enum.Enum):
    AUTO_TIMING = 0
    TRIGGER_EXPOSURE = 1


class M3_GainCaps(enum.IntEnum):
    M3_C10pre = 1 << 7
    M3_C15sh = 1 << 10
    M3_C30sh = 1 << 11
    M3_C50sh = 1 << 12
    M3_C225ACsh = 1 << 13
    M3_C15pre = 1 << 14


class scanParameters:
    enable = 0


class Pattern:
    pass


class Detector:
    pass


class Mythen3(Detector):
    def __init__(self, *args, **kwargs):
        raise RuntimeError("fake slsdet: there is no detector, use fakedetector.FakeMythen3")


def install():
    """Put this module in place of slsdet if the real one is not installed.
    Returns True if the fake is in use."""
    try:
        import slsdet  # noqa: F401
        return getattr(sys.modules["slsdet"], "__fake__", False)
    except ImportError:
        pass
    fake = types.ModuleType("slsdet")
    fake.__fake__ = True
    for name in ("dacIndex", "runStatus", "detectorSettings", "timingMode", "M3_GainCaps",
                 "scanParameters", "Pattern", "Detector", "Mythen3"):
        setattr(fake, name, globals()[name])
    lookup = types.ModuleType("slsdet.lookup")
    lookup.view = lookup.find = lambda *a, **k: None
    fake.lookup = lookup
    sys.modules["slsdet"] = fake
    sys.modules["slsdet.lookup"] = lookup
    return True
