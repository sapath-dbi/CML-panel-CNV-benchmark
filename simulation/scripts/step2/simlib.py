import bisect
import hashlib

DESIGNS = ["V1", "V1_Twist25kb", "V1_Twist50kb", "V1_Twist100kb"]
DEL = ("chr7", 50344825, 50395530)
MAX_FRAGMENT = 1000


class Targets:

    def __init__(self, path):
        raw = {}
        with open(path) as fh:
            for line in fh:
                f = line.split("\t")
                raw.setdefault(f[0], []).append((int(f[1]), int(f[2])))
        self.starts, self.ends = {}, {}
        for c, v in raw.items():
            v.sort()
            s_, e_ = [], []
            for s, e in v:
                if e_ and s <= e_[-1]:
                    e_[-1] = max(e_[-1], e)
                else:
                    s_.append(s)
                    e_.append(e)
            self.starts[c], self.ends[c] = s_, e_

    def overlaps(self, c, s, e):
        st = self.starts.get(c)
        if st is None:
            return False
        i = bisect.bisect_left(st, e) - 1
        return i >= 0 and self.ends[c][i] > s


def uniform(seed, purpose, qname):
    h = hashlib.blake2b(("%s|%s|%s" % (seed, purpose, qname)).encode("ascii"), digest_size=8).digest()
    return int.from_bytes(h, "big") / 18446744073709551616.0
