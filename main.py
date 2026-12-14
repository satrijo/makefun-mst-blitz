import os


def solve():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    fname = os.listdir(in_dir)[0]
    fd = os.open(f"{in_dir}/{fname}", os.O_RDONLY)
    sz = os.fstat(fd).st_size
    raw = os.read(fd, sz)
    if len(raw) < sz:
        chunks = [raw]
        rem_sz = sz - len(raw)
        while rem_sz > 0:
            chunk = os.read(fd, rem_sz)
            if not chunk:
                break
            chunks.append(chunk)
            rem_sz -= len(chunk)
        raw = b"".join(chunks)
    os.close(fd)

    nl = raw.find(b"\n")
    first = raw[:nl].split() if nl >= 0 else raw.split()
    n = int(first[0])
    m = int(first[1])

    if n <= 1:
        ans = 0
    elif m < n - 1:
        ans = -1
    else:
        ans = None
        if m > n * 5:
            # Lazy byte-level Filter-Kruskal for dense graphs:
            # sample edge weights, partition by canonical decimal bytes before int() conversion,
            # run Kruskal on light edges, then resolve remaining crossing edges.
            toks = raw.split()
            ub = toks[2::3]
            vb = toks[3::3]
            wb = toks[4::3]
            step = max(1, m >> 8)
            samp = sorted(map(int, wb[::step]))
            k = int(len(samp) * min(0.35, (5.5 * n) / m))
            if k < 4:
                k = 4
            if k >= len(samp):
                k = len(samp) - 1
            if samp[k] < samp[-1]:
                piv_b = str(samp[k]).encode()
                plen = len(piv_b)
                _len = len
                _int = int
                low_edges = sorted(
                    (_int(b), _int(ub[i]), _int(vb[i]))
                    for i, b in enumerate(wb)
                    if (lb := _len(b)) <= plen and (lb < plen or b <= piv_b)
                )
                p = [-1] * n
                total = 0
                need = n - 1
                for w, u, v in low_edges:
                    pu = p[u]
                    pv = p[v]
                    if pu >= 0:
                        if pu == pv:
                            continue
                        ppu = p[pu]
                        if ppu < 0:
                            u = pu
                            pu = ppu
                        else:
                            u0 = u
                            u = ppu
                            pu = p[u]
                            while pu >= 0:
                                u = pu
                                pu = p[u]
                            p[u0] = u
                    if pv >= 0:
                        ppv = p[pv]
                        if ppv < 0:
                            v = pv
                            pv = ppv
                        else:
                            v0 = v
                            v = ppv
                            pv = p[v]
                            while pv >= 0:
                                v = pv
                                pv = p[v]
                            p[v0] = v
                    if u != v:
                        if pu > pv:
                            u, v = v, u
                        p[u] = pu + pv
                        p[v] = u
                        total += w
                        need -= 1
                        if not need:
                            break
                if not need:
                    ans = total
                else:
                    if need == 1:
                        iso = -1
                        for x in range(n):
                            if p[x] == -1:
                                iso = x
                                break
                        if iso >= 0:
                            iso_b = str(iso).encode()
                            best_w = -1
                            idx = 0
                            u_index = ub.index
                            while True:
                                try:
                                    idx = u_index(iso_b, idx)
                                except ValueError:
                                    break
                                if vb[idx] != iso_b:
                                    w = int(wb[idx])
                                    if best_w < 0 or w < best_w:
                                        best_w = w
                                idx += 1
                            idx = 0
                            v_index = vb.index
                            while True:
                                try:
                                    idx = v_index(iso_b, idx)
                                except ValueError:
                                    break
                                if ub[idx] != iso_b:
                                    w = int(wb[idx])
                                    if best_w < 0 or w < best_w:
                                        best_w = w
                                idx += 1
                            ans = total + best_w if best_w >= 0 else -1
                    if ans is None:
                        root = [0] * n
                        for x in range(n):
                            r = x
                            while p[r] >= 0:
                                r = p[r]
                            root[x] = r
                        us = list(map(int, ub))
                        vs = list(map(int, vb))
                        if need == 1:
                            best_w = -1
                            for i in range(m):
                                if root[us[i]] != root[vs[i]]:
                                    w = int(wb[i])
                                    if best_w < 0 or w < best_w:
                                        best_w = w
                            ans = total + best_w if best_w >= 0 else -1
                        else:
                            rem = sorted(
                                (int(wb[i]), us[i], vs[i])
                                for i in range(m)
                                if root[us[i]] != root[vs[i]]
                            )
                            for w, u, v in rem:
                                pu = p[u]
                                pv = p[v]
                                if pu >= 0:
                                    if pu == pv:
                                        continue
                                    ppu = p[pu]
                                    if ppu < 0:
                                        u = pu
                                        pu = ppu
                                    else:
                                        u0 = u
                                        u = ppu
                                        pu = p[u]
                                        while pu >= 0:
                                            u = pu
                                            pu = p[u]
                                        p[u0] = u
                                if pv >= 0:
                                    ppv = p[pv]
                                    if ppv < 0:
                                        v = pv
                                        pv = ppv
                                    else:
                                        v0 = v
                                        v = ppv
                                        pv = p[v]
                                        while pv >= 0:
                                            v = pv
                                            pv = p[v]
                                        p[v0] = v
                                if u != v:
                                    if pu > pv:
                                        u, v = v, u
                                    p[u] = pu + pv
                                    p[v] = u
                                    total += w
                                    need -= 1
                                    if not need:
                                        break
                            ans = total if not need else -1

        if ans is None:
            # General Kruskal path: bulk C int parse, indirect Timsort,
            # negative-size single-array union-find with depth-2+ root jump.
            toks = raw.split()
            nums = list(map(int, toks))
            us = nums[2::3]
            vs = nums[3::3]
            ws = nums[4::3]
            if m == n - 1:
                order = range(m)
            else:
                order = list(range(m))
                order.sort(key=ws.__getitem__)
            p = [-1] * n
            total = 0
            need = n - 1
            for i in order:
                u = us[i]
                v = vs[i]
                pu = p[u]
                pv = p[v]
                if pu >= 0:
                    if pu == pv:
                        continue
                    ppu = p[pu]
                    if ppu < 0:
                        u = pu
                        pu = ppu
                    else:
                        u0 = u
                        u = ppu
                        pu = p[u]
                        while pu >= 0:
                            u = pu
                            pu = p[u]
                        p[u0] = u
                if pv >= 0:
                    ppv = p[pv]
                    if ppv < 0:
                        v = pv
                        pv = ppv
                    else:
                        v0 = v
                        v = ppv
                        pv = p[v]
                        while pv >= 0:
                            v = pv
                            pv = p[v]
                        p[v0] = v
                if u != v:
                    if pu > pv:
                        u, v = v, u
                    p[u] = pu + pv
                    p[v] = u
                    total += ws[i]
                    need -= 1
                    if not need:
                        break
            ans = total if not need else -1

    out_name = fname[:-3] + ".out" if fname.endswith(".in") else fname + ".out"
    ofd = os.open(
        f"{out_dir}/{out_name}",
        os.O_WRONLY | os.O_CREAT | os.O_TRUNC,
        0o644,
    )
    os.write(ofd, f"{ans}\n".encode())
    os.close(ofd)
    os._exit(0)


solve()
