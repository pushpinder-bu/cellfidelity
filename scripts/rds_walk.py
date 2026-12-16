"""Walk an uncompressed XDR .RDS without loading it: big vectors are recorded
as (offset, length) stubs and skipped with a seek. Enough of R's serialize
format to read a Seurat object; stops loudly on anything it does not know."""
import sys, struct, pickle, numpy as np


class RDSUnsupported(ValueError):
    """A part of the stream this reader does not implement.

    A ValueError, not a SystemExit, on purpose. A Seurat object keeps
    byte-compiled closures (SEXP type 21) in `commands`/`tools`, after every
    slot anyone here wants, so hitting one is a reason to stop reading -- not
    a reason to throw away the gigabytes that parsed correctly and kill the
    caller's process. The caller decides whether what it got is enough.
    SystemExit does not inherit from Exception, so `except Exception` around
    a walk could not catch it and survey_seurat lost every slot it had read.
    """

BIG = 3_000_000
class Stub:
    # `head` is the first few values, kept so that a caller can ask what KIND
    # of numbers a skipped vector holds (counts or normalised) without a second
    # pass. Costs 32 KB per stubbed vector and saves a rewind on a gzip stream.
    def __init__(s, off, n, dt, head=None): s.off, s.n, s.dt, s.head = off, n, dt, head
    def __repr__(s): return f"<stub {s.dt} n={s.n:,} @{s.off}>"
class Node:
    __slots__ = ("t", "v", "a")
    def __init__(s, t, v=None, a=None): s.t, s.v, s.a = t, v, a or {}
class R:
    def __init__(s, path):
        s.f = open(path, "rb", buffering=1 << 22); s.refs = []
        assert s.f.read(2) == b"X\n"
        ver, s.wr, _ = s.i(), s.i(), s.i()
        if ver == 3: s.f.read(s.i())
    def i(s): return struct.unpack(">i", s.f.read(4))[0]
    def length(s):
        n = s.i()
        if n == -1: hi, lo = struct.unpack(">II", s.f.read(8)); n = (hi << 32) + lo
        return n
    def vec(s, dt, size):
        n = s.length(); off = s.f.tell()
        if n > BIG:
            k = min(n, 4096)
            head = np.frombuffer(s.f.read(k * size), dtype=dt)
            s.f.seek(off + n * size)
            return Stub(off, n, dt, head)
        return np.frombuffer(s.f.read(n * size), dtype=dt)
    def attrs(s):
        it = s.item(); out = {}
        if isinstance(it, Node) and it.t == 2:
            for tag, val in it.v: out[tag] = val
        return out
    def pairlist(s, flags):
        items = []
        while True:
            a = s.attrs() if flags & 0x200 else None
            tag = s.item() if flags & 0x400 else None
            items.append((tag, s.item()))
            flags = s.i()
            if flags & 0xFF != 2:
                s.item(flags); break
        return Node(2, items)
    def item(s, flags=None):
        if flags is None: flags = s.i()
        t = flags & 0xFF; has_attr = flags & 0x200; has_tag = flags & 0x400
        if t in (254, 253, 242, 241, 251, 250, 252): return None
        if t == 255:
            idx = flags >> 8
            if idx == 0: idx = s.i()
            return s.refs[idx - 1]
        if t in (249, 248, 247):
            assert s.i() == 0; n = s.i(); v = [s.item() for _ in range(n)]
            s.refs.append(("ns", v)); return ("ns", v)
        if t == 4:
            s.i(); e = Node(4); s.refs.append(e)
            e.v = [s.item() for _ in range(4)]; return e
        if t == 1:
            name = s.item(); s.refs.append(name); return name
        if t == 2: return s.pairlist(flags)
        if t in (3, 5, 6, 17):
            a = s.attrs() if has_attr else {}
            tag = s.item() if has_tag else None
            car = s.item(); cdr = s.item()
            return Node(t, (tag, car, cdr), a)
        if t == 22:
            e = Node(22); s.refs.append(e); e.v = (s.item(), s.item())
            if has_attr: e.a = s.attrs()
            return e
        if t == 23:
            e = Node(23); s.refs.append(e)
            if has_attr: e.a = s.attrs()
            return e
        if t in (7, 8): return Node(t, s.f.read(s.i()).decode())
        if t == 9:
            n = s.i()
            return None if n == -1 else s.f.read(n).decode("utf-8", "replace")
        if t == 238:
            info, state, attr = s.item(), s.item(), s.item()
            cls = info.v[0][1] if isinstance(info, Node) else "?"
            a = {tag: val for tag, val in attr.v} if isinstance(attr, Node) and attr.t == 2 else {}
            if cls in ("compact_intseq", "compact_realseq"):
                n, start, inc = [float(x) for x in state.v]
                v = start + inc * np.arange(int(n))
                return Node(13 if cls == "compact_intseq" else 14, v, a)
            if cls.startswith("wrap_"):
                # `state` is a pairlist for some writers and a plain list for
                # others, so its first element is either (tag, value) or the
                # value. Taking the tuple raised AttributeError on five of the
                # ten CReM objects (15 Dec).
                inner = state.v[0][1] if state.t == 2 else state.v[0]
                if isinstance(inner, Node):
                    inner.a.update(a)
                return inner
            if cls == "deferred_string":
                arg = state.v[0][1]
                return Node(16, [str(x) for x in np.asarray(arg.v)], a)
            raise RDSUnsupported(f"unhandled ALTREP class {cls!r} at {s.f.tell()}")
        if t == 10 or t == 13: v = s.vec(">i4", 4)
        elif t == 14: v = s.vec(">f8", 8)
        elif t == 15: v = s.vec(">c16", 16)
        elif t == 24: n = s.length(); off = s.f.tell(); s.f.seek(off + n); v = Stub(off, n, "raw")
        elif t == 16: v = [s.item() for _ in range(s.length())]
        elif t in (19, 20): v = [s.item() for _ in range(s.length())]
        elif t == 25: v = None
        else: raise RDSUnsupported(f"unhandled SEXP type {t} at offset {s.f.tell()}")
        node = Node(t, v)
        if has_attr: node.a = s.attrs()
        return node
if __name__ == "__main__":
    sys.setrecursionlimit(100000)
    r = R(sys.argv[1]); top = r.item()
    print("parsed to offset", r.f.tell(), "writer R", r.wr >> 16, (r.wr >> 8) & 255, r.wr & 255)
    pickle.dump(top, open(sys.argv[2], "wb"), protocol=4)
    print("slots:", list(top.a))
