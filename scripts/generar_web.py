#!/usr/bin/env python3
"""
Genera results/index.html (anexo web interactivo 100% offline) a partir de los
CSV exportados por el nucleo en C++ (src/experimentos.cpp) y del grafo original.

Uso:
    python3 scripts/generar_web.py
"""

import csv
import json
import math
import os
import random
import sys
from collections import Counter, defaultdict

try:
    import networkx as nx  # Opcional: si existe, usa Louvain oficial
    HAS_NX = True
except ImportError:
    HAS_NX = False


COMM_PALETTE = [
    [0.22, 0.74, 0.97],  # sky
    [0.98, 0.44, 0.52],  # rose
    [0.20, 0.83, 0.60],  # emerald
    [0.98, 0.75, 0.14],  # amber
    [0.65, 0.55, 0.98],  # violet
    [0.98, 0.57, 0.24],  # orange
    [0.18, 0.83, 0.75],  # teal
    [0.95, 0.45, 0.71],  # pink
    [0.64, 0.90, 0.21],  # lime
    [0.50, 0.55, 0.97],  # indigo
    [0.96, 0.62, 0.04],  # yellow-orange
    [0.38, 0.65, 0.98],  # blue
]


def hex_from_rgb(rgb):
    r, g, b = (int(max(0, min(1, c)) * 255) for c in rgb)
    return f"#{r:02x}{g:02x}{b:02x}"


def load_csv_dicts(path):
    if not os.path.exists(path):
        print(f"[ERROR] No existe '{path}'. Ejecuta primero: make run", file=sys.stderr)
        sys.exit(1)
    with open(path, "r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def load_edgelist(path):
    if not os.path.exists(path):
        print(f"[ERROR] No existe el dataset '{path}'.", file=sys.stderr)
        sys.exit(1)
    adj = defaultdict(set)
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            u, v = int(parts[0]), int(parts[1])
            if u == v:
                continue
            adj[u].add(v)
            adj[v].add(u)
    nodes = sorted(adj.keys())
    adj_sorted = {u: sorted(adj[u]) for u in nodes}
    return nodes, adj_sorted


def detect_communities(nodes, adj, seed=42):
    """Detecta comunidades con Louvain (si hay NetworkX) o LPA determinista."""
    if HAS_NX and hasattr(nx, "community") and hasattr(nx.community, "louvain_communities"):
        G = nx.Graph()
        G.add_nodes_from(nodes)
        for u in nodes:
            for v in adj[u]:
                if u < v:
                    G.add_edge(u, v)
        raw_comms = list(nx.community.louvain_communities(G, seed=seed))
        raw_comms.sort(key=len, reverse=True)
        algo_name = "Louvain (NetworkX)"
    else:
        rng = random.Random(seed)
        labels = {u: u for u in nodes}
        order = list(nodes)
        for _ in range(18):
            rng.shuffle(order)
            changed = 0
            for u in order:
                nbrs = adj[u]
                if not nbrs:
                    continue
                cnt = Counter(labels[v] for v in nbrs)
                max_f = max(cnt.values())
                best = sorted(lbl for lbl, f in cnt.items() if f == max_f)[0]
                if best != labels[u]:
                    labels[u] = best
                    changed += 1
            if changed == 0:
                break
        groups = defaultdict(list)
        for u, lbl in labels.items():
            groups[lbl].append(u)
        raw_comms = sorted(groups.values(), key=len, reverse=True)
        algo_name = "Label Propagation (stdlib)"

    if len(raw_comms) > 12:
        big = [sorted(c) for c in raw_comms[:11]]
        other = sorted(u for c in raw_comms[11:] for u in c)
        comms = big + ([other] if other else [])
    else:
        comms = [sorted(c) for c in raw_comms]

    node_comm = {}
    for cid, c in enumerate(comms):
        for u in c:
            node_comm[u] = cid
    return comms, node_comm, algo_name


def build_metagraph_data(nodes, adj, comms, node_comm, nodos_by_id, algo_name):
    k = len(comms)
    inter = Counter()
    internal = [0] * k
    tarjan_cnt = [0] * k
    hub_cnt = [0] * k
    deg_sum = [0] * k

    for u in nodes:
        cu = node_comm[u]
        deg_sum[cu] += len(adj[u])
        rec = nodos_by_id.get(u)
        if rec:
            if rec["es_tarjan"] == 1:
                tarjan_cnt[cu] += 1
            if rec["es_hub"] == 1:
                hub_cnt[cu] += 1
        for v in adj[u]:
            if u >= v:
                continue
            cv = node_comm[v]
            if cu == cv:
                internal[cu] += 1
            else:
                key = (cu, cv) if cu < cv else (cv, cu)
                inter[key] += 1

    W, H = 640.0, 390.0
    cx, cy = W * 0.5, H * 0.5
    pos = []
    for i in range(k):
        ang = (2.0 * math.pi * i / max(k, 1)) - math.pi * 0.5
        rx, ry = 215.0, 132.0
        pos.append([cx + rx * math.cos(ang), cy + ry * math.sin(ang)])

    radii = [12.0 + math.sqrt(len(comms[i])) * 1.12 for i in range(k)]
    for _ in range(90):
        fx = [0.0] * k
        fy = [0.0] * k
        for i in range(k):
            for j in range(i + 1, k):
                dx = pos[j][0] - pos[i][0]
                dy = pos[j][1] - pos[i][1]
                d = math.hypot(dx, dy) or 1e-4
                min_d = radii[i] + radii[j] + 24.0
                if d < min_d:
                    push = (min_d - d) * 0.25
                    ux, uy = dx / d, dy / d
                    fx[i] -= ux * push; fy[i] -= uy * push
                    fx[j] += ux * push; fy[j] += uy * push
                w = inter.get((i, j), 0)
                if w > 0 and d > min_d + 16.0:
                    pull = min(1.5, math.log1p(w) * 0.08)
                    ux, uy = dx / d, dy / d
                    fx[i] += ux * pull; fy[i] += uy * pull
                    fx[j] -= ux * pull; fy[j] -= uy * pull
        for i in range(k):
            fx[i] += (cx - pos[i][0]) * 0.012
            fy[i] += (cy - pos[i][1]) * 0.012
            pos[i][0] = max(radii[i] + 18, min(W - radii[i] - 18, pos[i][0] + max(-10, min(10, fx[i]))))
            pos[i][1] = max(radii[i] + 18, min(H - radii[i] - 18, pos[i][1] + max(-10, min(10, fy[i]))))

    meta_nodes = []
    for i, c in enumerate(comms):
        sz = len(c)
        max_e = sz * (sz - 1) / 2 if sz > 1 else 1
        meta_nodes.append({
            "id": i,
            "size": sz,
            "color": hex_from_rgb(COMM_PALETTE[i % len(COMM_PALETTE)]),
            "x": round(pos[i][0], 1),
            "y": round(pos[i][1], 1),
            "r": round(radii[i], 1),
            "internal": internal[i],
            "avgDeg": round(deg_sum[i] / max(sz, 1), 1),
            "density": round(internal[i] / max_e, 3),
            "tarjan": tarjan_cnt[i],
            "hubs": hub_cnt[i],
        })

    meta_edges = [
        {"a": a, "b": b, "w": w}
        for (a, b), w in sorted(inter.items(), key=lambda x: -x[1])
        if w >= 2
    ][:48]

    return {"algo": algo_name, "width": int(W), "height": int(H), "nodes": meta_nodes, "edges": meta_edges}


def build_radial_snapshot(nodes, adj, node_comm, nodos_by_id, p0, dist_key, blocked_key=None, max_sample=260):
    rings = defaultdict(list)
    blocked = []
    protected = []
    for u in nodes:
        rec = nodos_by_id[u]
        d = rec[dist_key]
        if d >= 0:
            rings[d].append(u)
        elif blocked_key and rec[blocked_key] == 1:
            blocked.append(u)
        else:
            protected.append(u)

    max_d = max(rings.keys()) if rings else 0
    ring_counts = [len(rings.get(d, [])) for d in range(max_d + 1)]
    reached = sum(ring_counts)

    rng = random.Random(42)
    selected = {p0}
    for u in nodos_by_id:
        rec = nodos_by_id[u]
        if rec["es_tarjan"] == 1 or rec["es_hub"] == 1:
            selected.add(u)

    remaining = max(0, max_sample - len(selected))
    denom = max(1, len(nodes) - len(selected))
    for d in range(max_d + 1):
        pool = [u for u in rings[d] if u not in selected]
        quota = max(1 if pool else 0, int(round(remaining * len(pool) / denom)))
        rng.shuffle(pool)
        selected.update(pool[:quota])
    prot_pool = [u for u in protected if u not in selected]
    if prot_pool:
        quota = max(4, min(len(prot_pool), int(round(remaining * len(prot_pool) / denom))))
        rng.shuffle(prot_pool)
        selected.update(prot_pool[:quota])

    cx, cy = 220.0, 210.0
    max_r = 166.0 if not protected else 142.0
    coords = {}
    pts = []
    edges = []

    for d in range(max_d + 1):
        in_ring = sorted((u for u in rings[d] if u in selected), key=lambda x: (node_comm[x], x))
        r = 0.0 if d == 0 else (max_r * d / max(max_d, 1))
        m = max(len(in_ring), 1)
        for idx, u in enumerate(in_ring):
            ang = 2.0 * math.pi * idx / m - math.pi * 0.5 + d * 0.19
            x = cx + r * math.cos(ang)
            y = cy + r * math.sin(ang)
            coords[u] = (x, y)
            rec = nodos_by_id[u]
            pts.append({
                "id": u,
                "x": round(x, 1),
                "y": round(y, 1),
                "d": d,
                "st": "p0" if u == p0 else ("shield" if (blocked_key and rec[blocked_key] == 1) else "hit"),
                "c": hex_from_rgb(COMM_PALETTE[node_comm[u] % len(COMM_PALETTE)]),
            })

    for d in range(1, max_d + 1):
        in_ring = [u for u in rings[d] if u in coords]
        prev_ring = set(u for u in rings[d - 1] if u in coords)
        for u in in_ring:
            parents = [v for v in adj[u] if v in prev_ring]
            if not parents:
                continue
            p = parents[0]
            edges.append([
                round(coords[p][0], 1), round(coords[p][1], 1),
                round(coords[u][0], 1), round(coords[u][1], 1),
            ])

    outer_r = 178.0
    outer_nodes = [(u, "shield") for u in sorted(blocked)] + [(u, "safe") for u in sorted(protected) if u in selected]
    if outer_nodes:
        m = len(outer_nodes)
        for idx, (u, st) in enumerate(outer_nodes):
            ang = 2.0 * math.pi * idx / m - math.pi * 0.5
            x = cx + outer_r * math.cos(ang)
            y = cy + outer_r * math.sin(ang)
            pts.append({
                "id": u,
                "x": round(x, 1),
                "y": round(y, 1),
                "d": -1,
                "st": st,
                "c": "#22d3ee" if st == "shield" else "#34d399",
            })

    return {
        "maxD": max_d,
        "ringCounts": ring_counts,
        "reached": reached,
        "blocked": len(blocked),
        "protected": len(protected),
        "pts": pts,
        "edges": edges,
    }


def compute_hierarchical_3d_layout(nodes, adj, comms, node_comm, seed=42):
    rng = random.Random(seed)
    k = len(comms)
    golden = math.pi * (3.0 - math.sqrt(5.0))

    centers = []
    for i in range(k):
        y = 1.0 - (i / max(k - 1, 1)) * 2.0 if k > 1 else 0.0
        radius = math.sqrt(max(0.0, 1.0 - y * y))
        theta = golden * i
        scale = 36.0 + (i % 3) * 5.0
        centers.append([math.cos(theta) * radius * scale, y * scale * 0.85, math.sin(theta) * radius * scale])

    inter = Counter()
    for u in nodes:
        cu = node_comm[u]
        for v in adj[u]:
            if u < v:
                cv = node_comm[v]
                if cu != cv:
                    key = (cu, cv) if cu < cv else (cv, cu)
                    inter[key] += 1

    for _ in range(55):
        disp = [[0.0, 0.0, 0.0] for _ in range(k)]
        for i in range(k):
            for j in range(i + 1, k):
                dx = centers[j][0] - centers[i][0]
                dy = centers[j][1] - centers[i][1]
                dz = centers[j][2] - centers[i][2]
                d = math.sqrt(dx * dx + dy * dy + dz * dz) or 1e-4
                min_d = 30.0 + (math.sqrt(len(comms[i])) + math.sqrt(len(comms[j]))) * 0.68
                if d < min_d:
                    f = (min_d - d) * 0.24
                    ux, uy, uz = dx / d, dy / d, dz / d
                    disp[i][0] -= ux * f; disp[i][1] -= uy * f; disp[i][2] -= uz * f
                    disp[j][0] += ux * f; disp[j][1] += uy * f; disp[j][2] += uz * f
                w = inter.get((i, j), 0)
                if w > 0 and d > min_d + 10.0:
                    f = min(1.1, math.log1p(w) * 0.08)
                    ux, uy, uz = dx / d, dy / d, dz / d
                    disp[i][0] += ux * f; disp[i][1] += uy * f; disp[i][2] += uz * f
                    disp[j][0] -= ux * f; disp[j][1] -= uy * f; disp[j][2] -= uz * f
        for i in range(k):
            centers[i][0] = (centers[i][0] + disp[i][0]) * 0.985
            centers[i][1] = (centers[i][1] + disp[i][1]) * 0.985
            centers[i][2] = (centers[i][2] + disp[i][2]) * 0.985

    pos = {}
    for cid, c in enumerate(comms):
        cx, cy, cz = centers[cid]
        c_sorted = sorted(c, key=lambda u: (-len(adj[u]), u))
        m = len(c_sorted)
        c_rad = 6.2 + (m ** 0.36) * 2.15
        for idx, u in enumerate(c_sorted):
            t = (idx + 0.5) / max(m, 1)
            shell = 0.22 + 0.85 * (t ** 0.55)
            y = 1.0 - (idx / max(m - 1, 1)) * 2.0 if m > 1 else 0.0
            rad_xz = math.sqrt(max(0.0, 1.0 - y * y))
            theta = golden * idx + cid * 1.1
            jitter = rng.uniform(0.92, 1.08)
            r = c_rad * shell * jitter
            pos[u] = [
                cx + math.cos(theta) * rad_xz * r,
                cy + y * r,
                cz + math.sin(theta) * rad_xz * r,
            ]

    for _ in range(6):
        new_pos = {}
        for u in nodes:
            nbrs = adj[u]
            if not nbrs:
                new_pos[u] = pos[u]
                continue
            step = max(1, len(nbrs) // 24)
            sx = sy = sz = 0.0
            cnt = 0
            for v in nbrs[::step]:
                pv = pos[v]
                w = 1.0 if node_comm[u] == node_comm[v] else 0.22
                sx += pv[0] * w; sy += pv[1] * w; sz += pv[2] * w
                cnt += w
            pu = pos[u]
            ax, ay, az = sx / cnt, sy / cnt, sz / cnt
            blend = 0.22
            new_pos[u] = [
                pu[0] + (ax - pu[0]) * blend,
                pu[1] + (ay - pu[1]) * blend,
                pu[2] + (az - pu[2]) * blend,
            ]
        pos = new_pos

    mx = sum(pos[u][0] for u in nodes) / len(nodes)
    my = sum(pos[u][1] for u in nodes) / len(nodes)
    mz = sum(pos[u][2] for u in nodes) / len(nodes)
    max_norm = 1.0
    for u in nodes:
        p = pos[u]
        p[0] -= mx; p[1] -= my; p[2] -= mz
        d = math.sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2])
        if d > max_norm:
            max_norm = d
    factor = 50.0 / max_norm
    for u in nodes:
        p = pos[u]
        p[0] *= factor; p[1] *= factor; p[2] *= factor
    return pos


def build_base_edges(nodes, adj, node_comm, nodos_by_id, id_to_idx, max_edges=6500, seed=42):
    """Prioriza aristas internas para evitar una telarana diagonal que tape nodos."""
    rng = random.Random(seed)
    bridges = []
    special = []
    normal = []

    for u in nodes:
        cu = node_comm[u]
        ru = nodos_by_id[u]
        u_key = ru["es_tarjan"] == 1 or ru["es_hub"] == 1
        iu = id_to_idx[u]
        for v in adj[u]:
            if u >= v:
                continue
            iv = id_to_idx[v]
            rv = nodos_by_id[v]
            if cu != node_comm[v]:
                bridges.append((iu, iv))
            elif u_key or rv["es_tarjan"] == 1 or rv["es_hub"] == 1:
                special.append((iu, iv))
            else:
                normal.append((iu, iv))

    rng.shuffle(bridges)
    rng.shuffle(special)
    rng.shuffle(normal)

    n_bridges = min(len(bridges), int(max_edges * 0.14))
    n_special = min(len(special), int(max_edges * 0.16))
    n_normal = min(len(normal), max_edges - n_bridges - n_special)
    chosen = bridges[:n_bridges] + special[:n_special] + normal[:n_normal]

    if len(chosen) < max_edges:
        extra = max_edges - len(chosen)
        chosen.extend(special[n_special : n_special + extra])
    if len(chosen) < max_edges:
        extra = max_edges - len(chosen)
        chosen.extend(bridges[n_bridges : n_bridges + extra])

    flat = []
    for a, b in chosen:
        flat.append(a)
        flat.append(b)
    return flat


HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="es" data-theme="dark">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>AED1 · Tema 4 — Propagación y Cortafuegos en Grafos</title>
<style>
  :root {
    --bg: #080d18;
    --surface: #0f172a;
    --surface-2: #162036;
    --border: rgba(148, 163, 184, 0.16);
    --text: #e2e8f0;
    --muted: #94a3b8;
    --accent: #38bdf8;
    --rose: #fb7185;
    --emerald: #34d399;
    --amber: #fbbf24;
    --violet: #a78bfa;
    --slate-line: rgba(148, 163, 184, 0.25);
    --shadow: 0 18px 40px rgba(2, 6, 23, 0.48);
    --radius: 16px;
  }
  [data-theme="light"] {
    --bg: #f4f7fb;
    --surface: #ffffff;
    --surface-2: #eef2f7;
    --border: rgba(15, 23, 42, 0.11);
    --text: #0f172a;
    --muted: #475569;
    --accent: #0284c7;
    --rose: #e11d48;
    --emerald: #059669;
    --amber: #d97706;
    --violet: #7c3aed;
    --slate-line: rgba(15, 23, 42, 0.16);
    --shadow: 0 12px 30px rgba(15, 23, 42, 0.08);
  }
  * { box-sizing: border-box; }
  html { scroll-behavior: smooth; }
  body {
    margin: 0;
    font-family: Inter, system-ui, -apple-system, Segoe UI, Roboto, sans-serif;
    background: var(--bg);
    color: var(--text);
    line-height: 1.5;
  }
  a { color: inherit; text-decoration: none; }
  .topbar {
    position: sticky; top: 0; z-index: 40;
    backdrop-filter: blur(14px);
    background: color-mix(in srgb, var(--bg) 82%, transparent);
    border-bottom: 1px solid var(--border);
  }
  .topbar-inner {
    max-width: 1280px; margin: 0 auto; padding: 11px 20px;
    display: flex; align-items: center; gap: 14px; flex-wrap: wrap;
  }
  .brand { font-weight: 800; font-size: 14px; letter-spacing: 0.02em; display: flex; align-items: center; gap: 8px; }
  .brand-dot { width: 10px; height: 10px; border-radius: 50%; background: var(--accent); box-shadow: 0 0 12px var(--accent); }
  .nav { display: flex; gap: 6px; flex-wrap: wrap; margin-left: auto; }
  .nav a {
    font-size: 12.5px; color: var(--muted); padding: 6px 10px; border-radius: 8px;
    transition: background .15s, color .15s;
  }
  .nav a:hover { background: var(--surface-2); color: var(--text); }
  .top-actions { display: flex; gap: 8px; }
  .btn {
    border: 1px solid var(--border); background: var(--surface); color: var(--text);
    padding: 7px 12px; border-radius: 9px; font-size: 12.5px; font-weight: 600;
    cursor: pointer; transition: all .15s; display: inline-flex; align-items: center; gap: 6px;
  }
  .btn:hover { border-color: var(--accent); background: var(--surface-2); }
  .btn.on { background: color-mix(in srgb, var(--accent) 20%, var(--surface)); border-color: var(--accent); color: var(--accent); }
  .btn.active-shield { background: rgba(34, 211, 238, 0.16); border-color: #22d3ee; color: #22d3ee; }
  .btn.active-origin { background: rgba(251, 191, 36, 0.18); border-color: var(--amber); color: var(--amber); }

  .wrap { max-width: 1280px; margin: 0 auto; padding: 26px 20px 64px; }
  section { margin-top: 38px; scroll-margin-top: 72px; }
  .hero {
    background: radial-gradient(circle at 12% 15%, rgba(56, 189, 248, 0.15), transparent 46%),
                radial-gradient(circle at 86% 20%, rgba(251, 113, 133, 0.12), transparent 42%),
                var(--surface);
    border: 1px solid var(--border); border-radius: 22px; padding: 30px 28px; box-shadow: var(--shadow);
  }
  .pill {
    display: inline-flex; align-items: center; gap: 6px; font-size: 11.5px; font-weight: 700;
    letter-spacing: .04em; text-transform: uppercase; color: var(--accent);
    background: color-mix(in srgb, var(--accent) 13%, transparent);
    border: 1px solid color-mix(in srgb, var(--accent) 30%, transparent);
    padding: 4px 10px; border-radius: 999px;
  }
  h1 { margin: 12px 0 8px; font-size: clamp(25px, 3.6vw, 38px); line-height: 1.16; letter-spacing: -0.02em; }
  h2 { margin: 0 0 6px; font-size: 22px; letter-spacing: -0.01em; }
  .lead { margin: 0; max-width: 78ch; color: var(--muted); font-size: 14.5px; }
  .sec-head { display: flex; justify-content: space-between; align-items: flex-end; gap: 12px; flex-wrap: wrap; margin-bottom: 14px; }
  .sec-sub { margin: 0; color: var(--muted); font-size: 13.5px; max-width: 75ch; }

  .kpis { display: grid; grid-template-columns: repeat(auto-fit, minmax(190px, 1fr)); gap: 12px; margin-top: 20px; }
  .kpi { background: var(--surface-2); border: 1px solid var(--border); border-radius: 14px; padding: 14px 16px; }
  .kpi-lbl { font-size: 12px; color: var(--muted); font-weight: 600; }
  .kpi-val { font-size: 26px; font-weight: 800; margin: 4px 0 2px; font-variant-numeric: tabular-nums; }
  .kpi-note { font-size: 12px; color: var(--muted); }

  .grid-2 { display: grid; grid-template-columns: 1.25fr 0.75fr; gap: 14px; }
  .grid-2-eq { display: grid; grid-template-columns: 1fr 1fr; gap: 14px; }
  .grid-4 { display: grid; grid-template-columns: repeat(4, 1fr); gap: 12px; }
  @media (max-width: 980px) {
    .grid-2, .grid-2-eq { grid-template-columns: 1fr; }
    .grid-4 { grid-template-columns: repeat(2, 1fr); }
  }
  @media (max-width: 560px) { .grid-4 { grid-template-columns: 1fr; } }

  .card {
    background: var(--surface); border: 1px solid var(--border); border-radius: var(--radius);
    padding: 18px; box-shadow: var(--shadow);
  }
  .card h3 { margin: 0 0 8px; font-size: 15.5px; }
  .mono { font-family: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace; }
  .muted { color: var(--muted); }
  .callout {
    margin-top: 12px; padding: 12px 14px; border-radius: 12px; font-size: 13px;
    background: color-mix(in srgb, var(--accent) 8%, var(--surface-2));
    border-left: 3px solid var(--accent);
  }
  .callout.warn {
    background: color-mix(in srgb, var(--amber) 9%, var(--surface-2));
    border-left-color: var(--amber);
  }
  .tag {
    display: inline-block; font-size: 11px; font-weight: 700; padding: 2px 8px; border-radius: 999px;
    border: 1px solid var(--border); background: var(--surface-2);
  }

  .chip-row { display: flex; gap: 8px; flex-wrap: wrap; align-items: center; margin-bottom: 10px; }
  .chip {
    display: inline-flex; align-items: center; gap: 6px; padding: 5px 10px; border-radius: 999px;
    font-size: 12px; font-weight: 600; cursor: pointer; user-select: none;
    border: 1px solid var(--border); background: var(--surface-2); color: var(--text);
  }
  .chip.off { opacity: 0.42; }
  .swatch { width: 10px; height: 10px; border-radius: 3px; }
  svg.chart { width: 100%; height: auto; display: block; overflow: visible; }
  .axis-txt { font-size: 11px; fill: var(--muted); }
  .grid-ln { stroke: var(--slate-line); stroke-dasharray: 3 4; stroke-width: 1; }

  .input, select {
    background: var(--surface-2); color: var(--text); border: 1px solid var(--border);
    border-radius: 9px; padding: 7px 10px; font-size: 12.5px; outline: none;
  }
  .input:focus, select:focus { border-color: var(--accent); }

  /* Laboratorio 3D */
  .lab-shell {
    background: var(--surface); border: 1px solid var(--border); border-radius: 18px;
    overflow: hidden; box-shadow: var(--shadow); display: flex; flex-direction: column;
  }
  .lab-shell.expanded {
    position: fixed; inset: 0; z-index: 999; border-radius: 0; border: none; height: 100vh;
  }
  .lab-body { display: grid; grid-template-columns: 294px 1fr; min-height: 590px; flex: 1; }
  .lab-shell.expanded .lab-body { min-height: 0; height: calc(100vh - 54px); }
  @media (max-width: 920px) { .lab-body { grid-template-columns: 1fr; } }
  .lab-side {
    background: var(--surface); border-right: 1px solid var(--border); padding: 14px;
    display: flex; flex-direction: column; gap: 11px; overflow-y: auto;
  }
  .lab-group label { display: block; font-size: 11px; font-weight: 700; text-transform: uppercase; letter-spacing: .04em; color: var(--muted); margin-bottom: 5px; }
  .lab-group select { width: 100%; }
  .btn-grid { display: grid; grid-template-columns: 1fr 1fr; gap: 6px; }
  .btn-grid-3 { display: grid; grid-template-columns: repeat(3, 1fr); gap: 6px; }
  .lab-kpis { display: grid; grid-template-columns: 1fr 1fr; gap: 8px; }
  .lab-kpi { background: var(--surface-2); border: 1px solid var(--border); border-radius: 10px; padding: 8px 10px; }
  .lab-kpi b { display: block; font-size: 18px; font-variant-numeric: tabular-nums; }
  .lab-kpi span { font-size: 11px; color: var(--muted); }
  .slider-row { display: flex; flex-direction: column; gap: 3px; font-size: 12px; color: var(--muted); }
  .slider-hdr { display: flex; justify-content: space-between; }
  input[type="range"] { width: 100%; accent-color: var(--accent); cursor: pointer; }

  .legend-box {
    background: var(--surface-2); border: 1px solid var(--border); border-radius: 10px;
    padding: 9px 10px; font-size: 11.5px; display: flex; flex-direction: column; gap: 5px;
  }
  .legend-item { display: flex; align-items: center; gap: 7px; color: var(--text); }
  .dot-ring { width: 10px; height: 10px; border-radius: 50%; border: 2px solid #fbbf24; flex-shrink: 0; }
  .dot-hex { width: 10px; height: 10px; border-radius: 2px; transform: rotate(45deg); flex-shrink: 0; }
  .dot-sq { width: 10px; height: 10px; border-radius: 3px; flex-shrink: 0; }

  .lab-stage {
    position: relative; background: #081020;
    min-height: 470px; overflow: hidden;
  }
  #glCanvas { width: 100%; height: 100%; display: block; cursor: grab; touch-action: none; }
  #glCanvas.grabbing { cursor: grabbing; }
  #btnExpand3D { position: absolute; top: 10px; right: 12px; z-index: 7; background: rgba(15,23,42,.88); color: #e2e8f0; border-color: rgba(148,163,184,.4); }
  .split-line { position: absolute; top: 0; bottom: 0; left: 50%; width: 2px; background: rgba(255,255,255,.35); pointer-events: none; z-index: 5; display: none; }
  .split-tag {
    position: absolute; top: 12px; z-index: 6; display: none; pointer-events: none;
    background: rgba(8,13,24,.90); border: 1px solid rgba(56,189,248,.45); color: #f8fafc;
    padding: 5px 11px; border-radius: 9px; font-size: 12px; font-weight: 700;
    font-variant-numeric: tabular-nums; box-shadow: 0 6px 18px rgba(0,0,0,.35);
  }
  #splitTagL { left: 12px; }
  #splitTagR { left: calc(50% + 12px); }
  .lab-hint {
    position: absolute; bottom: 10px; left: 12px; z-index: 5; pointer-events: none;
    background: rgba(8,13,24,.78); color: #cbd5e1; border: 1px solid rgba(148,163,184,.22);
    padding: 4px 9px; border-radius: 8px; font-size: 11px;
  }
  .lab-toast {
    position: absolute; bottom: 14px; left: 50%; transform: translateX(-50%); z-index: 8;
    display: none; background: rgba(15,23,42,.95); color: #f8fafc;
    border: 1px solid rgba(56,189,248,.55); padding: 7px 14px; border-radius: 999px;
    font-size: 12px; font-weight: 700; box-shadow: 0 10px 26px rgba(0,0,0,.45); white-space: nowrap;
  }
  .gl-err {
    position: absolute; top: 52px; left: 12px; right: 12px; z-index: 10; display: none;
    background: rgba(127,29,29,.95); color: #fecaca; border: 1px solid #f87171;
    border-radius: 10px; padding: 10px 12px; font-size: 11.5px; white-space: pre-wrap;
    font-family: ui-monospace, SFMono-Regular, Menlo, monospace; max-height: 180px; overflow: auto;
  }
  .lab-timeline {
    border-top: 1px solid var(--border); background: var(--surface-2); padding: 10px 14px;
    display: flex; align-items: center; gap: 10px; flex-wrap: wrap;
  }
  .lab-timeline input[type="range"] { flex: 1; min-width: 140px; }

  #tip {
    position: fixed; z-index: 1200; pointer-events: none; display: none;
    background: rgba(9, 14, 26, 0.96); color: #f8fafc;
    border: 1px solid rgba(148, 163, 184, 0.35); border-radius: 10px;
    padding: 8px 11px; font-size: 12px; max-width: 280px; box-shadow: 0 10px 28px rgba(0,0,0,.45);
  }
  .tip-row { display: flex; justify-content: space-between; gap: 14px; font-size: 11.5px; color: #cbd5e1; margin-top: 2px; }
  .tip-row b { color: #fff; font-variant-numeric: tabular-nums; }

  .war-bar { display: flex; align-items: center; gap: 10px; margin-top: 12px; flex-wrap: wrap; }
  footer { margin-top: 44px; padding-top: 18px; border-top: 1px solid var(--border); color: var(--muted); font-size: 12.5px; display: flex; justify-content: space-between; flex-wrap: wrap; gap: 8px; }

  @media print {
    :root, [data-theme="dark"] {
      --bg: #ffffff; --surface: #ffffff; --surface-2: #f8fafc;
      --border: #cbd5e1; --text: #0f172a; --muted: #475569; --shadow: none;
    }
    .topbar, .top-actions, #lab3d { display: none !important; }
    .card, .hero { break-inside: avoid; }
    body { font-size: 11pt; }
  }
</style>
</head>
<body>

<header class="topbar">
  <div class="topbar-inner">
    <div class="brand"><span class="brand-dot"></span><span>AED1 · Tema 4 · Cortafuegos en Grafos</span></div>
    <nav class="nav">
      <a href="#resumen">Resumen</a>
      <a href="#tiempos">Tiempos C++</a>
      <a href="#cortafuegos">Cortafuegos</a>
      <a href="#guerra">Guerra Info</a>
      <a href="#estructura">Estructura</a>
      <a href="#lab3d">Lab 3D</a>
    </nav>
    <div class="top-actions">
      <button class="btn" id="btnTheme" title="Cambiar tema">☀ Claro</button>
      <button class="btn" id="btnPrint" title="Imprimir anexo">🖨 PDF</button>
    </div>
  </div>
</header>

<main class="wrap">
  <section id="resumen" class="hero">
    <span class="pill">Anexo interactivo reproducible · UMU AED1</span>
    <h1>Propagación de información y estrategias de contención en redes sociales</h1>
    <p class="lead">
      Panel generado automáticamente a partir de los CSV exportados por el núcleo en C++ (<span class="mono">src/grafo.cpp</span>, <span class="mono">src/algoritmos.cpp</span> y <span class="mono">src/experimentos.cpp</span>). Complementa la memoria en PDF mostrando comparativas de cortafuegos, guerra de información, estructura de comunidades y un laboratorio 3D interactivo 100% offline.
    </p>
    <div class="kpis" id="heroKpis"></div>
  </section>

  <section id="tiempos">
    <div class="sec-head">
      <div>
        <h2>Tiempos de ejecución C++ y memoria</h2>
        <p class="sec-sub">Medición en microsegundos sobre la lista de adyacencia del grafo completo (<span id="lblBudget"></span>).</p>
      </div>
    </div>
    <div class="grid-4" id="algoCards"></div>
    <div class="callout" id="archNote"></div>
  </section>

  <section id="cortafuegos">
    <div class="sec-head">
      <div>
        <h2>Comparativa de cortafuegos (BPA + BPP)</h2>
        <p class="sec-sub">Evolución de la propagación desde el paciente cero y fragmentación resultante bajo el mismo presupuesto de cuentas bloqueadas.</p>
      </div>
      <div style="display:flex;gap:6px">
        <button class="btn on" id="btnModeAcum">Acumulado</button>
        <button class="btn" id="btnModeWave">Por oleada</button>
      </div>
    </div>
    <div class="grid-2">
      <div class="card">
        <h3>Curvas de alcance por paso BPA</h3>
        <div class="chip-row" id="propLegend"></div>
        <svg id="svgProp" class="chart" viewBox="0 0 680 320"></svg>
      </div>
      <div class="card">
        <h3>Fragmentación (islas BPP) y nodos salvados</h3>
        <svg id="svgFrag" class="chart" viewBox="0 0 420 320"></svg>
        <div class="callout warn" id="delayCallout"></div>
      </div>
    </div>

    <div class="card" style="margin-top:14px;">
      <h3>Comparador de presupuesto (Hubs / Aleatorio vs. Tarjan)</h3>
      <div class="chip-row">
        <label for="selEstrategiaK" class="muted" style="font-size:12.5px;">Estrategia:</label>
        <select id="selEstrategiaK">
          <option value="hubs">Hubs</option>
          <option value="aleat">Aleatorio</option>
        </select>
        <label for="selNumEscudos" class="muted" style="font-size:12.5px;">Escudos (k):</label>
        <select id="selNumEscudos">
          <option value="5">5</option>
          <option value="10">10</option>
          <option value="20">20</option>
          <option value="40" selected>40</option>
          <option value="60">60</option>
          <option value="80">80</option>
          <option value="100">100</option>
        </select>
      </div>
      <div class="kpis">
        <div class="kpi">
          <div class="kpi-lbl" id="lblEstK">Hubs (k = 40)</div>
          <div class="kpi-val" id="valAlcK">-</div>
          <div class="kpi-note" id="noteCompsK">- islas DFS</div>
        </div>
        <div class="kpi">
          <div class="kpi-lbl" id="lblTarjanK">Tarjan (fijo)</div>
          <div class="kpi-val" id="valAlcTarjan">-</div>
          <div class="kpi-note" id="noteCompsTarjan">- islas DFS</div>
        </div>
      </div>
    </div>
  </section>

  <section id="guerra">
    <div class="sec-head">
      <div>
        <h2>Guerra de información (retraso r = 1 vs. r = 2)</h2>
        <p class="sec-sub">Dos BPA simultáneas desde el paciente cero (Fake News) y el hub de desmentido. En empate en el mismo paso prevalece el desmentido.</p>
      </div>
    </div>
    <div class="card">
      <div class="grid-2-eq">
        <div>
          <div style="display:flex;justify-content:space-between;align-items:baseline;margin-bottom:6px">
            <h3 style="margin:0">Retraso r = 1</h3>
            <span class="mono" style="font-size:12px" id="warStat1"></span>
          </div>
          <svg id="svgWar1" class="chart" viewBox="0 0 500 250"></svg>
        </div>
        <div>
          <div style="display:flex;justify-content:space-between;align-items:baseline;margin-bottom:6px">
            <h3 style="margin:0">Retraso r = 2</h3>
            <span class="mono" style="font-size:12px" id="warStat2"></span>
          </div>
          <svg id="svgWar2" class="chart" viewBox="0 0 500 250"></svg>
        </div>
      </div>
      <div class="war-bar">
        <button class="btn" id="warPlay">▶ Reproducir</button>
        <input type="range" id="warSlider" min="0" max="7" step="1" value="7">
        <span class="mono" style="font-size:12.5px;min-width:64px" id="warStepLbl">Paso 0</span>
        <span style="font-size:12px;color:var(--muted);margin-left:auto">
          <span style="color:var(--rose)">■</span> Fake News &nbsp;
          <span style="color:var(--accent)">■</span> Desmentido
        </span>
      </div>
      <div class="callout" id="warCallout"></div>
    </div>
  </section>

  <section id="estructura">
    <div class="sec-head">
      <div>
        <h2>Estructura simplificada: comunidades y árbol radial</h2>
        <p class="sec-sub">Resumen topológico del grafo completo para explicar dónde se sitúan los cuellos de botella de Tarjan.</p>
      </div>
    </div>
    <div class="grid-2-eq">
      <div class="card">
        <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;margin-bottom:8px">
          <h3 style="margin:0">Meta-grafo de comunidades</h3>
          <span class="tag" id="commAlgoTag"></span>
        </div>
        <svg id="svgMeta" class="chart" viewBox="0 0 640 390"></svg>
        <p class="muted" style="font-size:12px;margin:8px 0 0">Pasa el ratón por cada círculo para ver miembros, densidad interna, nodos Tarjan y Hubs.</p>
      </div>
      <div class="card">
        <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;margin-bottom:8px">
          <h3 style="margin:0">Árbol BPA radial (muestra fiel)</h3>
          <div style="display:flex;gap:6px">
            <button class="btn on" id="radNormal">Sin bloqueo</button>
            <button class="btn" id="radTarjan">Tarjan</button>
          </div>
        </div>
        <svg id="svgRadial" class="chart" viewBox="0 0 440 420"></svg>
        <p class="muted" id="radStats" style="font-size:12px;margin:8px 0 0"></p>
      </div>
    </div>
  </section>

  <section id="lab3d">
    <div class="sec-head">
      <div>
        <h2>Laboratorio 3D interactivo (WebGL)</h2>
        <p class="sec-sub">Recalcula BPA, BPP (islas) y guerra de información directamente en el navegador sobre la lista de adyacencia CSR.</p>
      </div>
    </div>
    <div class="lab-shell" id="labShell">
      <div class="lab-body">
        <aside class="lab-side">
          <div class="lab-group">
            <label id="labLblL">Escenario</label>
            <select id="selLeft">
              <option value="tarjan">Tarjan (puentes)</option>
              <option value="normal">Sin intervención</option>
              <option value="aleat">Aleatorio</option>
              <option value="hubs">Hubs (mayor grado)</option>
              <option value="dinamico">Tarjan dinámico (p2)</option>
              <option value="guerra1">Guerra Info (r=1)</option>
              <option value="guerra2">Guerra Info (r=2)</option>
              <option value="custom">Tu defensa</option>
            </select>
          </div>
          <div class="lab-group" id="labRightWrap" style="display:none">
            <label>Comparación derecha</label>
            <select id="selRight">
              <option value="normal">Sin intervención</option>
              <option value="aleat">Aleatorio</option>
              <option value="hubs">Hubs (mayor grado)</option>
              <option value="tarjan">Tarjan (puentes)</option>
              <option value="dinamico">Tarjan dinámico (p2)</option>
              <option value="guerra1">Guerra Info (r=1)</option>
              <option value="guerra2">Guerra Info (r=2)</option>
            </select>
          </div>
          <div class="lab-group">
            <label>Herramienta de clic en nodos</label>
            <div class="btn-grid">
              <button class="btn active-shield" id="toolShield">🛡 Escudo</button>
              <button class="btn" id="toolOrigin">🎯 Paciente 0</button>
            </div>
          </div>
          <div class="lab-group">
            <label>Escudos rápidos</label>
            <div class="btn-grid-3">
              <button class="btn" id="btnPresetTarjan">Tarjan</button>
              <button class="btn" id="btnPresetHubs">Hubs</button>
              <button class="btn" id="btnClearShields">Limpiar</button>
            </div>
          </div>
          <div class="lab-group">
            <label>Vista</label>
            <div class="btn-grid">
              <button class="btn" id="btnSplit">Pantalla doble</button>
              <button class="btn" id="btnComm">Comunidades</button>
              <button class="btn on" id="btnNodes">Nodos</button>
              <button class="btn on" id="btnEdges">Aristas</button>
              <button class="btn on" id="btnRotate" style="grid-column:span 2;justify-content:center">Auto-rotar</button>
            </div>
            <button class="btn" id="btnResetCam" style="width:100%;margin-top:6px;justify-content:center">↺ Centrar cámara</button>
          </div>
          <div class="lab-group">
            <div class="slider-row">
              <div class="slider-hdr"><span>Tamaño de nodo</span><b id="valNodeScale" class="mono">1.00</b></div>
              <input type="range" id="nodeScale" min="0.35" max="2.80" step="0.05" value="1.00">
            </div>
            <div class="slider-row" style="margin-top:6px">
              <div class="slider-hdr"><span>Opacidad de aristas</span><b id="valEdgeOpacity" class="mono">0.24</b></div>
              <input type="range" id="edgeOpacity" min="0" max="0.90" step="0.01" value="0.24">
            </div>
          </div>
          <div class="lab-kpis">
            <div class="lab-kpi"><b id="lk1" style="color:var(--rose)">0</b><span id="lk1s">alcanzados</span></div>
            <div class="lab-kpi"><b id="lk2" style="color:var(--emerald)">0</b><span id="lk2s">salvados</span></div>
            <div class="lab-kpi"><b id="lkSh" style="color:#22d3ee">0</b><span id="lkP0">escudos</span></div>
            <div class="lab-kpi"><b id="lkCo">1</b><span>islas BPP</span></div>
          </div>
          <div class="legend-box">
            <div style="font-weight:700;color:var(--muted);font-size:10.5px;text-transform:uppercase">Leyenda de colores</div>
            <div class="legend-item"><span class="dot-ring"></span>Paciente cero (origen BPA)</div>
            <div class="legend-item"><span class="dot-hex" style="background:#22d3ee"></span>Escudo Tarjan (puente)</div>
            <div class="legend-item"><span class="dot-hex" style="background:#d670ff"></span>Escudo Hub (alto grado)</div>
            <div class="legend-item"><span class="dot-sq" style="background:#fb7185"></span>Alcanzado / Fake News</div>
            <div class="legend-item"><span class="dot-sq" style="background:#38bdf8"></span>Desmentido (Guerra Info)</div>
            <div class="legend-item"><span class="dot-sq" style="background:#34d399"></span>Protegido / sin contagio</div>
            <div class="legend-item"><span class="dot-sq" style="background:linear-gradient(135deg,#38bdf8,#a78bfa,#fbbf24)"></span>Comunidades (al activar)</div>
          </div>
        </aside>
        <div class="lab-stage" id="labStage">
          <canvas id="glCanvas"></canvas>
          <button class="btn" id="btnExpand3D">⛶ Pantalla completa</button>
          <div class="split-line" id="labSplitLine"></div>
          <div class="split-tag" id="splitTagL"></div>
          <div class="split-tag" id="splitTagR"></div>
          <div class="gl-err" id="glErr"></div>
          <div class="lab-hint">Arrastra: rotar · Shift+Arrastra / Clic der.: desplazar · Rueda: zoom · Doble clic: reset</div>
          <div class="lab-toast" id="labToast"></div>
        </div>
      </div>
      <div class="lab-timeline">
        <button class="btn" id="labPlayBtn">⏸ Pausa</button>
        <button class="btn" id="labRestartBtn">⟲ Reiniciar</button>
        <input type="range" id="labTimeline" min="0" max="8" step="0.05" value="0">
        <span class="mono" style="font-size:12.5px;min-width:74px" id="labStepLbl">Paso 0.0</span>
        <select id="labSpeed">
          <option value="0.28">0.5×</option>
          <option value="0.52" selected>1×</option>
          <option value="1.05">2×</option>
          <option value="1.9">3.5×</option>
        </select>
      </div>
    </div>
  </section>

  <footer>
    <span>AED1 · Tema 4 · Anexo web generado por <span class="mono">scripts/generar_web.py</span></span>
    <span>100 % offline · Sin CDN ni librerías externas en navegador</span>
  </footer>
</main>

<div id="tip"></div>

<script>
const DATA = __DATA_JSON__;
const M = DATA.metrics;
const PROP = DATA.prop;
const WAR = DATA.war;
const BARRIDO_K = DATA.barridoK || [];
const META_GRAPH = DATA.metaGraph;
const RADIAL = DATA.radial;
const G3 = DATA.graph3d;
const N = M.num_nodos;

const fmt = v => Number(v).toLocaleString("es-ES");
const tipEl = document.getElementById("tip");
function showTip(html, cx, cy) {
  tipEl.innerHTML = html;
  tipEl.style.display = "block";
  const r = tipEl.getBoundingClientRect();
  let x = cx + 14, y = cy + 14;
  if (x + r.width > window.innerWidth - 10) x = cx - r.width - 14;
  if (y + r.height > window.innerHeight - 10) y = cy - r.height - 14;
  tipEl.style.left = Math.max(8, x) + "px";
  tipEl.style.top = Math.max(8, y) + "px";
}
function hideTip() { tipEl.style.display = "none"; }

const btnTheme = document.getElementById("btnTheme");
btnTheme.onclick = () => {
  const root = document.documentElement;
  const isLight = root.getAttribute("data-theme") === "light";
  root.setAttribute("data-theme", isLight ? "dark" : "light");
  btnTheme.textContent = isLight ? "☀ Claro" : "🌙 Oscuro";
};
document.getElementById("btnPrint").onclick = () => window.print();

const lastP = PROP[PROP.length - 1];
const savedTarjan = Math.max(0, lastP.normal - lastP.tarjan);
document.getElementById("heroKpis").innerHTML = [
  ["Nodos / Aristas", `${fmt(M.num_nodos)} / ${fmt(M.num_aristas)}`, "Grafo no dirigido limpio"],
  ["Puntos de articulación", fmt(M.puntos_articulacion), "Detectados con Tarjan (O(V+E))"],
  ["Islas con Tarjan", fmt(M.componentes_tarjan), `Base sin bloqueo: ${fmt(M.componentes_base)}`],
  ["Distancia máx. BPA", `${M.dist_max} saltos`, `Desde paciente cero ID ${M.paciente_cero}`],
  ["Salvados por Tarjan", fmt(savedTarjan), `${(savedTarjan / N * 100).toFixed(1)}% de la red (${M.presupuesto_escudos} escudos)`],
].map(([l, v, n]) => `<div class="kpi"><div class="kpi-lbl">${l}</div><div class="kpi-val">${v}</div><div class="kpi-note">${n}</div></div>`).join("");

document.getElementById("lblBudget").textContent = `${M.presupuesto_escudos} escudos`;

const algoInfo = [
  ["BPA / BFS por oleadas", M.tiempo_bpa_us, "O(V + E)", "Calcula distancias mínimas y curvas de alcance desde el paciente cero."],
  ["BPP / DFS iterativa", M.tiempo_dfs_us, "O(V + E)", "Cuenta componentes conexas y tamaño de la mayor isla tras bloquear."],
  ["Prueba de ciclos", M.tiempo_ciclos_us, "O(V + E)", M.tiene_ciclos ? "Resultado: grafo con ciclos (para en el primero)." : "Resultado: grafo acíclico."],
  ["Articulación (Tarjan)", M.tiempo_tarjan_us, "O(V + E)", `Encuentra ${fmt(M.puntos_articulacion)} nodos puente usando nbpp y bajo.`],
];
document.getElementById("algoCards").innerHTML = algoInfo.map(([t, us, comp, desc]) =>
  `<div class="card"><div style="display:flex;justify-content:space-between;align-items:center;gap:6px"><h3 style="margin:0;font-size:14.5px">${t}</h3><span class="tag">${comp}</span></div>` +
  `<div class="mono" style="font-size:22px;font-weight:800;color:var(--accent);margin:8px 0 4px">${fmt(us)} µs</div>` +
  `<p class="muted" style="font-size:12.5px;margin:0">${desc}</p></div>`
).join("");

const matrixCells = M.num_nodos * M.num_nodos;
const listEntries = M.num_aristas * 2;
document.getElementById("archNote").innerHTML =
  `<strong>Ahorro de memoria real:</strong> una matriz booleana de adyacencia requeriría <b>${fmt(matrixCells)}</b> celdas; ` +
  `la lista de adyacencia almacena solo <b>${fmt(listEntries)}</b> referencias (${(matrixCells / Math.max(listEntries, 1)).toFixed(1)}× menos entradas).`;

const SERIES = [
  { key: "normal",   label: "Sin intervención", color: "#fb7185" },
  { key: "aleat",    label: "Aleatorio",        color: "#94a3b8" },
  { key: "hubs",     label: "Hubs",             color: "#a78bfa" },
  { key: "tarjan",   label: "Tarjan",           color: "#22d3ee" },
  { key: "dinamico", label: "Tarjan din. (p2)", color: "#fbbf24" },
];
const visibleSeries = new Set(SERIES.map(s => s.key));
let propWaveMode = false;

function renderPropLegend() {
  const host = document.getElementById("propLegend");
  host.innerHTML = SERIES.map(s =>
    `<span class="chip ${visibleSeries.has(s.key) ? "" : "off"}" data-key="${s.key}">` +
    `<span class="swatch" style="background:${s.color}"></span>${s.label}</span>`
  ).join("");
  host.querySelectorAll(".chip").forEach(el => {
    el.onclick = () => {
      const k = el.dataset.key;
      if (visibleSeries.has(k) && visibleSeries.size > 1) visibleSeries.delete(k);
      else visibleSeries.add(k);
      renderPropLegend();
      renderPropChart();
    };
  });
}

function getSeriesVals(key) {
  return PROP.map((r, i) => {
    if (!propWaveMode) return r[key];
    return i === 0 ? r[key] : Math.max(0, r[key] - PROP[i - 1][key]);
  });
}

function renderPropChart() {
  const svg = document.getElementById("svgProp");
  const W = 680, H = 320, pad = { l: 52, r: 22, t: 18, b: 36 };
  const iw = W - pad.l - pad.r, ih = H - pad.t - pad.b;
  const maxStep = Math.max(1, PROP.length - 1);

  let maxY = 10;
  SERIES.forEach(s => {
    if (!visibleSeries.has(s.key)) return;
    getSeriesVals(s.key).forEach(v => { if (v > maxY) maxY = v; });
  });
  maxY = Math.ceil(maxY / 500) * 500 || maxY;

  const sx = i => pad.l + (i / maxStep) * iw;
  const sy = v => pad.t + ih - (v / maxY) * ih;

  let out = "";
  for (let g = 0; g <= 4; g++) {
    const val = Math.round(maxY * g / 4);
    const y = sy(val);
    out += `<line class="grid-ln" x1="${pad.l}" y1="${y}" x2="${W - pad.r}" y2="${y}"/>`;
    out += `<text class="axis-txt" x="${pad.l - 8}" y="${y + 4}" text-anchor="end">${fmt(val)}</text>`;
  }
  for (let i = 0; i < PROP.length; i++) {
    const x = sx(i);
    out += `<text class="axis-txt" x="${x}" y="${H - 12}" text-anchor="middle">${PROP[i].paso}</text>`;
  }
  out += `<text class="axis-txt" x="${pad.l + iw / 2}" y="${H - 0}" text-anchor="middle">Paso de propagación BPA</text>`;

  SERIES.forEach(s => {
    if (!visibleSeries.has(s.key)) return;
    const vals = getSeriesVals(s.key);
    const d = vals.map((v, i) => `${i === 0 ? "M" : "L"}${sx(i).toFixed(1)},${sy(v).toFixed(1)}`).join(" ");
    out += `<path d="${d}" fill="none" stroke="${s.color}" stroke-width="2.6" stroke-linejoin="round" stroke-linecap="round"/>`;
    vals.forEach((v, i) => {
      out += `<circle cx="${sx(i).toFixed(1)}" cy="${sy(v).toFixed(1)}" r="3.4" fill="${s.color}"/>`;
    });
  });

  out += `<line id="propCross" x1="0" y1="${pad.t}" x2="0" y2="${pad.t + ih}" stroke="var(--accent)" stroke-dasharray="4 3" opacity="0"/>`;
  const bandW = iw / Math.max(PROP.length - 1, 1);
  for (let i = 0; i < PROP.length; i++) {
    const x = Math.max(pad.l, sx(i) - bandW * 0.5);
    const w = Math.min(bandW, W - pad.r - x);
    out += `<rect x="${x}" y="${pad.t}" width="${Math.max(w, 12)}" height="${ih}" fill="transparent" data-step="${i}"/>`;
  }
  svg.innerHTML = out;

  const cross = svg.querySelector("#propCross");
  svg.querySelectorAll("rect[data-step]").forEach(rect => {
    rect.onmousemove = e => {
      const i = Number(rect.dataset.step);
      const x = sx(i);
      cross.setAttribute("x1", x); cross.setAttribute("x2", x); cross.setAttribute("opacity", "0.7");
      const rows = SERIES.filter(s => visibleSeries.has(s.key)).map(s => {
        const val = getSeriesVals(s.key)[i];
        return `<div class="tip-row"><span><span style="color:${s.color}">●</span> ${s.label}</span><b>${fmt(val)} (${(val / N * 100).toFixed(1)}%)</b></div>`;
      }).join("");
      showTip(`<div style="font-weight:800;margin-bottom:4px">Paso ${PROP[i].paso} · ${propWaveMode ? "Por oleada" : "Acumulado"}</div>${rows}`, e.clientX, e.clientY);
    };
    rect.onmouseleave = () => { cross.setAttribute("opacity", "0"); hideTip(); };
  });
}

document.getElementById("btnModeAcum").onclick = e => {
  propWaveMode = false; e.target.classList.add("on");
  document.getElementById("btnModeWave").classList.remove("on");
  renderPropChart();
};
document.getElementById("btnModeWave").onclick = e => {
  propWaveMode = true; e.target.classList.add("on");
  document.getElementById("btnModeAcum").classList.remove("on");
  renderPropChart();
};

function renderFragChart() {
  const rows = [
    { label: "Sin bloqueo", comps: M.componentes_base,   alc: lastP.normal,   color: "#fb7185" },
    { label: "Aleatorio",   comps: M.componentes_aleat,  alc: lastP.aleat,    color: "#94a3b8" },
    { label: "Hubs",        comps: M.componentes_hubs,   alc: lastP.hubs,     color: "#a78bfa" },
    { label: "Tarjan",      comps: M.componentes_tarjan, alc: lastP.tarjan,   color: "#22d3ee" },
    { label: "Tarjan (p2)", comps: M.componentes_tarjan, alc: lastP.dinamico, color: "#fbbf24" },
  ];
  const maxC = Math.max(...rows.map(r => r.comps), 1);
  const svg = document.getElementById("svgFrag");
  const barH = 26, gap = 22, startY = 30, labelW = 92, maxW = 240;
  let out = `<text class="axis-txt" x="0" y="14" font-weight="700">Islas resultantes (BPP) · Salvados respecto al base</text>`;
  rows.forEach((r, i) => {
    const y = startY + i * (barH + gap);
    const w = Math.max(4, (r.comps / maxC) * maxW);
    const saved = Math.max(0, lastP.normal - r.alc);
    out += `<text class="axis-txt" x="${labelW - 8}" y="${y + 17}" text-anchor="end" style="fill:var(--text);font-weight:600">${r.label}</text>`;
    out += `<rect x="${labelW}" y="${y}" width="${maxW}" height="${barH}" rx="6" fill="var(--surface-2)"/>`;
    out += `<rect x="${labelW}" y="${y}" width="${w.toFixed(1)}" height="${barH}" rx="6" fill="${r.color}"/>`;
    out += `<text class="axis-txt" x="${labelW + maxW + 10}" y="${y + 12}" style="fill:var(--text);font-weight:700">${fmt(r.comps)} islas</text>`;
    out += `<text class="axis-txt" x="${labelW + maxW + 10}" y="${y + 24}">${fmt(saved)} salv.</text>`;
  });
  svg.innerHTML = out;

  const lostByDelay = Math.max(0, lastP.dinamico - lastP.tarjan);
  document.getElementById("delayCallout").innerHTML =
    `<strong>Coste del retraso (paso 2):</strong> actuar tarde con los mismos escudos de Tarjan deja expuestos a <b>${fmt(lostByDelay)}</b> nodos extra ` +
    `(de ${fmt(lastP.tarjan)} a ${fmt(lastP.dinamico)} alcanzados).`;
}

const warSlider = document.getElementById("warSlider");
const warMax = Math.max(0, WAR.length - 1);
warSlider.max = warMax;
warSlider.value = warMax;
let warTimer = null;

function drawWarArea(svgId, fakeKey, desmKey, curStep) {
  const svg = document.getElementById(svgId);
  const W = 500, H = 250, pad = { l: 46, r: 16, t: 14, b: 30 };
  const iw = W - pad.l - pad.r, ih = H - pad.t - pad.b;
  const sx = i => pad.l + (i / Math.max(warMax, 1)) * iw;
  const sy = v => pad.t + ih - (v / N) * ih;

  const pFake = [], pDesm = [];
  for (let i = 0; i < WAR.length; i++) {
    const f = WAR[i][fakeKey], d = WAR[i][desmKey];
    pFake.push([sx(i), sy(f)]);
    pDesm.push([sx(i), sy(Math.min(N, f + d))]);
  }
  const baseLine = `${sx(warMax)},${sy(0)} ${sx(0)},${sy(0)}`;
  const polyFake = pFake.map(p => p.map(v => v.toFixed(1)).join(",")).join(" ") + " " + baseLine;
  const polyDesm = pDesm.map(p => p.map(v => v.toFixed(1)).join(",")).join(" ") + " " +
                   pFake.slice().reverse().map(p => p.map(v => v.toFixed(1)).join(",")).join(" ");

  let out = `<rect x="${pad.l}" y="${pad.t}" width="${iw}" height="${ih}" fill="var(--surface-2)" rx="4"/>`;
  out += `<polygon points="${polyDesm}" fill="rgba(56,189,248,0.68)"/>`;
  out += `<polygon points="${polyFake}" fill="rgba(251,113,133,0.78)"/>`;
  for (let g = 0; g <= 4; g++) {
    const val = Math.round(N * g / 4);
    out += `<line class="grid-ln" x1="${pad.l}" y1="${sy(val)}" x2="${W - pad.r}" y2="${sy(val)}"/>`;
    out += `<text class="axis-txt" x="${pad.l - 6}" y="${sy(val) + 4}" text-anchor="end">${Math.round(g * 25)}%</text>`;
  }
  for (let i = 0; i < WAR.length; i++) {
    out += `<text class="axis-txt" x="${sx(i)}" y="${H - 10}" text-anchor="middle">${WAR[i].paso}</text>`;
  }
  const cx = sx(curStep);
  out += `<line x1="${cx}" y1="${pad.t}" x2="${cx}" y2="${pad.t + ih}" stroke="#fff" stroke-width="2" stroke-dasharray="4 3"/>`;
  svg.innerHTML = out;
}

function updateWar(stepIdx) {
  const i = Math.max(0, Math.min(warMax, Number(stepIdx)));
  const r = WAR[i];
  document.getElementById("warStepLbl").textContent = `Paso ${r.paso}`;
  document.getElementById("warStat1").innerHTML = `<span style="color:var(--rose)">Fake ${fmt(r.fake_r1)}</span> · <span style="color:var(--accent)">Desm ${fmt(r.desm_r1)}</span>`;
  document.getElementById("warStat2").innerHTML = `<span style="color:var(--rose)">Fake ${fmt(r.fake_r2)}</span> · <span style="color:var(--accent)">Desm ${fmt(r.desm_r2)}</span>`;
  drawWarArea("svgWar1", "fake_r1", "desm_r1", i);
  drawWarArea("svgWar2", "fake_r2", "desm_r2", i);
}
warSlider.oninput = e => updateWar(e.target.value);
const warPlay = document.getElementById("warPlay");
warPlay.onclick = () => {
  if (warTimer) { clearInterval(warTimer); warTimer = null; warPlay.textContent = "▶ Reproducir"; return; }
  let cur = Number(warSlider.value);
  if (cur >= warMax) cur = 0;
  warSlider.value = cur; updateWar(cur);
  warPlay.textContent = "⏸ Pausar";
  warTimer = setInterval(() => {
    cur++;
    if (cur > warMax) { clearInterval(warTimer); warTimer = null; warPlay.textContent = "▶ Reproducir"; return; }
    warSlider.value = cur; updateWar(cur);
  }, 650);
};
const lastW = WAR[warMax];
document.getElementById("warCallout").innerHTML =
  `<strong>Efecto acantilado entre r=1 y r=2:</strong> con 1 paso de retraso, el desmentido desde el hub elegido (ID ${M.hub_principal}) alcanza a <b>${fmt(lastW.desm_r1)}</b> nodos (${(lastW.desm_r1 / N * 100).toFixed(1)}%). ` +
  `Con 2 pasos de retraso, cae a <b>${fmt(lastW.desm_r2)}</b> (${(lastW.desm_r2 / N * 100).toFixed(1)}%), mientras el bulo conquista <b>${fmt(lastW.fake_r2)}</b> usuarios.`;

function renderMetaGraph() {
  document.getElementById("commAlgoTag").textContent = META_GRAPH.algo;
  const svg = document.getElementById("svgMeta");
  const nodeMap = {};
  META_GRAPH.nodes.forEach(n => nodeMap[n.id] = n);
  const maxW = Math.max(...META_GRAPH.edges.map(e => e.w), 1);

  let out = "";
  META_GRAPH.edges.forEach(e => {
    const a = nodeMap[e.a], b = nodeMap[e.b];
    if (!a || !b) return;
    const sw = 0.8 + (e.w / maxW) * 5.2;
    out += `<line x1="${a.x}" y1="${a.y}" x2="${b.x}" y2="${b.y}" stroke="var(--slate-line)" stroke-width="${sw.toFixed(1)}" stroke-linecap="round"/>`;
  });
  META_GRAPH.nodes.forEach(n => {
    out += `<g class="mg-node" data-id="${n.id}" style="cursor:pointer">` +
      `<circle cx="${n.x}" cy="${n.y}" r="${n.r}" fill="${n.color}" fill-opacity="0.82" stroke="#0f172a" stroke-width="1.6"/>` +
      `<text x="${n.x}" y="${n.y - 2}" text-anchor="middle" fill="#0f172a" font-size="11.5" font-weight="800">C${n.id}</text>` +
      `<text x="${n.x}" y="${n.y + 11}" text-anchor="middle" fill="#0f172a" font-size="9.5" font-weight="700">${n.size}</text>` +
      `</g>`;
  });
  svg.innerHTML = out;
  svg.querySelectorAll(".mg-node").forEach(g => {
    const n = nodeMap[Number(g.dataset.id)];
    g.onmousemove = e => showTip(
      `<div style="font-weight:800;margin-bottom:3px">Comunidad C${n.id}</div>` +
      `<div class="tip-row"><span>Miembros</span><b>${fmt(n.size)}</b></div>` +
      `<div class="tip-row"><span>Aristas internas</span><b>${fmt(n.internal)}</b></div>` +
      `<div class="tip-row"><span>Grado medio</span><b>${n.avgDeg}</b></div>` +
      `<div class="tip-row"><span>Escudos Tarjan / Hubs</span><b>${n.tarjan} / ${n.hubs}</b></div>`,
      e.clientX, e.clientY
    );
    g.onmouseleave = hideTip;
  });
}

function renderRadial(key) {
  const snap = RADIAL[key];
  const svg = document.getElementById("svgRadial");
  const cx = 220, cy = 210;
  const maxR = snap.protected > 0 ? 142 : 166;
  let out = "";
  for (let d = 1; d <= snap.maxD; d++) {
    const r = maxR * d / Math.max(snap.maxD, 1);
    out += `<circle cx="${cx}" cy="${cy}" r="${r.toFixed(1)}" fill="none" stroke="var(--slate-line)" stroke-dasharray="3 4"/>`;
  }
  if (snap.protected > 0 || snap.blocked > 0) {
    out += `<circle cx="${cx}" cy="${cy}" r="178" fill="none" stroke="rgba(52,211,153,0.45)" stroke-dasharray="5 5"/>`;
  }
  snap.edges.forEach(([x1, y1, x2, y2]) => {
    out += `<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" stroke="var(--slate-line)" stroke-width="0.9" opacity="0.65"/>`;
  });
  snap.pts.forEach(p => {
    const r = p.st === "p0" ? 7.5 : (p.st === "shield" ? 5.6 : 3.2);
    const fill = p.st === "p0" ? "#fbbf24" : (p.st === "shield" ? "#22d3ee" : (p.st === "safe" ? "#34d399" : p.c));
    out += `<circle cx="${p.x}" cy="${p.y}" r="${r}" fill="${fill}" stroke="#0f172a" stroke-width="${p.st === "p0" || p.st === "shield" ? 1.6 : 0.4}" data-pid="${p.id}" data-st="${p.st}" data-d="${p.d}" style="cursor:pointer"/>`;
  });
  svg.innerHTML = out;
  document.getElementById("radStats").innerHTML =
    `Alcanzados: <b>${fmt(snap.reached)}</b> · Bloqueados: <b>${fmt(snap.blocked)}</b> · Protegidos: <b>${fmt(snap.protected)}</b> · Distancia máx.: <b>${snap.maxD}</b>`;
  svg.querySelectorAll("circle[data-pid]").forEach(c => {
    c.onmousemove = e => {
      const st = c.dataset.st;
      const lbl = st === "p0" ? "Paciente cero" : (st === "shield" ? "Escudo bloqueado" : (st === "safe" ? "Protegido" : `Alcanzado (paso ${c.dataset.d})`));
      showTip(`<div style="font-weight:800">ID ${c.dataset.pid}</div><div class="tip-row"><span>Estado</span><b>${lbl}</b></div>`, e.clientX, e.clientY);
    };
    c.onmouseleave = hideTip;
  });
}
document.getElementById("radNormal").onclick = e => {
  e.target.classList.add("on"); document.getElementById("radTarjan").classList.remove("on"); renderRadial("normal");
};
document.getElementById("radTarjan").onclick = e => {
  e.target.classList.add("on"); document.getElementById("radNormal").classList.remove("on"); renderRadial("tarjan");
};

renderPropLegend();
renderPropChart();
renderFragChart();
updateWar(warMax);
renderMetaGraph();
renderRadial("normal");

function actualizarBarridoK() {
  const selEst = document.getElementById("selEstrategiaK");
  const selK = document.getElementById("selNumEscudos");
  if (!selEst || !selK || BARRIDO_K.length === 0) return;

  const est = selEst.value;
  const k = parseInt(selK.value, 10);
  const fila = BARRIDO_K.find(r => r.k === k) || BARRIDO_K[0];

  const nombre = est === "hubs" ? "Hubs" : "Aleatorio";
  const alc = est === "hubs" ? fila.alc_hubs : fila.alc_aleat;
  const comps = est === "hubs" ? fila.comps_hubs : fila.comps_aleat;

  document.getElementById("lblEstK").textContent = `${nombre} (k = ${fila.k})`;
  document.getElementById("valAlcK").textContent = fmt(alc);
  document.getElementById("noteCompsK").textContent = `${fmt(comps)} islas DFS`;

  document.getElementById("lblTarjanK").textContent = `Tarjan (fijo, k = ${fila.k_tarjan})`;
  document.getElementById("valAlcTarjan").textContent = fmt(fila.alc_tarjan);
  document.getElementById("noteCompsTarjan").textContent = `${fmt(fila.comps_tarjan)} islas DFS`;
}

document.getElementById("selEstrategiaK").addEventListener("change", actualizarBarridoK);
document.getElementById("selNumEscudos").addEventListener("change", actualizarBarridoK);
actualizarBarridoK();

// =========================================================================
// LABORATORIO 3D INTERACTIVO (WebGL 100% TRIANGLES billboard + LINES)
// Cero gl.POINTS, cero smoothstep invertido, cero precision mismatch.
// =========================================================================
(function init3D() {
  const canvas = document.getElementById("glCanvas");
  const stage = document.getElementById("labStage");
  const errBox = document.getElementById("glErr");
  const gl = canvas.getContext("webgl", { antialias: true, alpha: false });
  if (!gl) {
    stage.innerHTML = `<div style="padding:36px;color:#cbd5e1;text-align:center">Tu navegador no soporta WebGL.</div>`;
    return;
  }

  const glErrors = [];
  function reportErr(msg) {
    glErrors.push(msg);
    console.error(msg);
    errBox.textContent = glErrors.join("\n\n");
    errBox.style.display = "block";
  }

  const N3 = G3.numNodes;
  const P = new Float32Array(G3.pos);
  const CCOMM = new Float32Array(G3.commCol);
  // Radio en unidades del mundo (grafo contenido en esfera de radio ~50)
  const nodeSize = new Float32Array(N3);
  for (let i = 0; i < N3; i++) {
    nodeSize[i] = 0.36 + Math.min(1.05, Math.sqrt(G3.meta[i][1]) * 0.055);
  }
  const tarjanSet = new Set(G3.tarjanIds);
  const hubSet = new Set(G3.hubIds);
  const aleatSet = new Set(G3.aleatIds);

  const ADJ = new Array(N3);
  for (let i = 0; i < N3; i++) {
    const s = G3.adjOffsets[i], e = G3.adjOffsets[i + 1];
    const arr = new Int32Array(e - s);
    let prev = 0;
    for (let k = s, j = 0; k < e; k++, j++) {
      prev += G3.adjDelta[k];
      arr[j] = prev;
    }
    ADJ[i] = arr;
  }

  function hash01(i, seed) {
    let x = (i * 374761393 + seed * 668265263) | 0;
    x = ((x ^ (x >> 13)) * 1274126177) | 0;
    return ((x ^ (x >> 16)) >>> 0) / 4294967296;
  }

  function makeBlocked(shieldSet) {
    const b = new Uint8Array(N3);
    for (const idx of shieldSet) b[idx] = 1;
    return b;
  }

  function countComponentsJS(blocked) {
    const vis = new Uint8Array(N3);
    const stk = new Int32Array(N3);
    let comps = 0;
    for (let i = 0; i < N3; i++) {
      if (vis[i] || blocked[i]) continue;
      comps++;
      let top = 0; stk[top++] = i; vis[i] = 1;
      while (top > 0) {
        const u = stk[--top], nbrs = ADJ[u];
        for (let k = 0; k < nbrs.length; k++) {
          const w = nbrs[k];
          if (!vis[w] && !blocked[w]) { vis[w] = 1; stk[top++] = w; }
        }
      }
    }
    return comps;
  }

  function runBFSJS(p0, shieldMask, blockAtStep, seed) {
    const step = new Int32Array(N3).fill(-1);
    const arrF = new Float32Array(N3).fill(-1);
    const fac = new Float32Array(N3);
    const blockedActive = new Uint8Array(N3);
    const q = new Int32Array(N3);
    let head = 0, tail = 0;

    if (blockAtStep === 0 && shieldMask[p0]) {
      return { step, arrF, fac, reached: 0, maxArr: 1.5, sorted1: [], sorted2: [], edges: [] };
    }
    if (blockAtStep === 0) blockedActive.set(shieldMask);

    step[p0] = 0; arrF[p0] = 0; q[tail++] = p0;
    let t = 0;
    const sorted1 = [0];
    const edges = [];

    while (head < tail) {
      if (blockAtStep > 0 && t === blockAtStep) {
        for (let i = 0; i < N3; i++) if (shieldMask[i] && step[i] === -1) blockedActive[i] = 1;
      }
      const levelEnd = tail;
      while (head < levelEnd) {
        const u = q[head++], nbrs = ADJ[u];
        for (let k = 0; k < nbrs.length; k++) {
          const w = nbrs[k];
          if (step[w] === -1 && !blockedActive[w]) {
            step[w] = t + 1;
            const jit = hash01(w, seed) * 0.34;
            arrF[w] = t + 1 + jit;
            fac[w] = 0.0;
            q[tail++] = w;
            sorted1.push(arrF[w]);
            edges.push([u, w, t, 0.0]);
          }
        }
      }
      t++;
    }
    sorted1.sort((a, b) => a - b);
    return { step, arrF, fac, reached: tail, maxArr: Math.max(t - 0.5, 1.5), sorted1, sorted2: [], edges };
  }

  function runGuerraJS(pFake, pReal, retraso, shieldMask, seed) {
    const state = new Uint8Array(N3);
    const step = new Int32Array(N3).fill(-1);
    const arrF = new Float32Array(N3).fill(-1);
    const fac = new Float32Array(N3);
    let qF = [], qR = [];
    const sorted1 = [], sorted2 = [], edges = [];

    if (!shieldMask[pFake]) {
      state[pFake] = 1; step[pFake] = 0; arrF[pFake] = 0; fac[pFake] = 0.0; qF.push(pFake); sorted1.push(0);
    }
    if (retraso === 0 && state[pReal] === 0 && !shieldMask[pReal]) {
      state[pReal] = 2; step[pReal] = 0; arrF[pReal] = 0; fac[pReal] = 1.0; qR.push(pReal); sorted2.push(0);
    }

    let t = 0;
    while (qF.length > 0 || qR.length > 0 || t <= retraso) {
      const nR = [];
      for (let i = 0; i < qR.length; i++) {
        const u = qR[i], nbrs = ADJ[u];
        for (let k = 0; k < nbrs.length; k++) {
          const w = nbrs[k];
          if (state[w] === 0 && !shieldMask[w]) {
            state[w] = 2; step[w] = t + 1;
            const a = t + 1 + hash01(w, seed) * 0.34;
            arrF[w] = a; fac[w] = 1.0; nR.push(w);
            sorted2.push(a); edges.push([u, w, t, 1.0]);
          }
        }
      }
      const nF = [];
      for (let i = 0; i < qF.length; i++) {
        const u = qF[i], nbrs = ADJ[u];
        for (let k = 0; k < nbrs.length; k++) {
          const w = nbrs[k];
          if (state[w] === 0 && !shieldMask[w]) {
            state[w] = 1; step[w] = t + 1;
            const a = t + 1 + hash01(w, seed) * 0.34;
            arrF[w] = a; fac[w] = 0.0; nF.push(w);
            sorted1.push(a); edges.push([u, w, t, 0.0]);
          }
        }
      }
      qR = nR; qF = nF; t++;
      if (t === retraso && state[pReal] === 0 && !shieldMask[pReal]) {
        state[pReal] = 2; step[pReal] = t; arrF[pReal] = t; fac[pReal] = 1.0; qR.push(pReal); sorted2.push(t);
      }
    }
    sorted1.sort((a, b) => a - b);
    sorted2.sort((a, b) => a - b);
    return { step, arrF, fac, reached: sorted1.length, maxArr: Math.max(t - 0.5, 1.5), sorted1, sorted2, edges };
  }

  const FS_PREC = `#ifdef GL_FRAGMENT_PRECISION_HIGH\nprecision highp float;\n#else\nprecision mediump float;\n#endif\n`;

  function compileShader(type, src, label) {
    const s = gl.createShader(type);
    gl.shaderSource(s, src);
    gl.compileShader(s);
    if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) {
      reportErr(`[Shader ${label}] ` + (gl.getShaderInfoLog(s) || "error de compilacion"));
    }
    return s;
  }
  function makeProg(label, vs, fs, attribs, uniforms) {
    const p = gl.createProgram();
    gl.attachShader(p, compileShader(gl.VERTEX_SHADER, vs, label + " VS"));
    gl.attachShader(p, compileShader(gl.FRAGMENT_SHADER, FS_PREC + fs, label + " FS"));
    attribs.forEach((n, idx) => gl.bindAttribLocation(p, idx, n));
    gl.linkProgram(p);
    if (!gl.getProgramParameter(p, gl.LINK_STATUS)) {
      reportErr(`[Link ${label}] ` + (gl.getProgramInfoLog(p) || "error de enlace"));
    }
    const u = {};
    uniforms.forEach(n => { u[n] = gl.getUniformLocation(p, n); });
    return { p, u };
  }
  function disAll(k) { for (let i = 0; i < k; i++) gl.disableVertexAttribArray(i); }

  const QUAD_CORNERS = [-1, -1, 1, -1, 1, 1, -1, -1, 1, 1, -1, 1];

  // 1) Aristas base (LINES, sin uniformes compartidos VS/FS)
  const progBase = makeProg("Base",
    `attribute vec3 aPos; attribute vec3 aCol; attribute float aBr;
     uniform mat4 uMVP; uniform float uDist;
     varying vec3 vCol; varying float vBr; varying float vFog;
     void main() {
       vec4 cp = uMVP * vec4(aPos, 1.0);
       gl_Position = cp;
       vCol = aCol; vBr = aBr;
       float depthT = clamp((cp.w - (uDist - 52.0)) / 104.0, 0.0, 1.0);
       vFog = 1.0 - depthT * 0.55;
     }`,
    `uniform float uBaseAlpha, uColorComm;
     varying vec3 vCol; varying float vBr; varying float vFog;
     void main() {
       vec3 neutral = vec3(0.48, 0.64, 0.88);
       vec3 c = mix(neutral, vCol, uColorComm * 0.90);
       float bridgeScale = mix(0.72, 0.25, uColorComm);
       float typeScale = vBr > 0.5 ? bridgeScale : 0.80;
       float a = clamp(uBaseAlpha * typeScale * vFog, 0.0, 0.82);
       gl_FragColor = vec4(c, a);
     }`,
    ["aPos", "aCol", "aBr"],
    ["uMVP", "uBaseAlpha", "uColorComm", "uDist"]
  );

  // 2) Nodos como esferas billboard (TRIANGLES, opacas con DEPTH_TEST real)
  const progNode = makeProg("Nodes",
    `attribute vec3 aPos; attribute vec3 aCol; attribute vec2 aCorner;
     attribute float aArr; attribute float aFac; attribute float aSize;
     uniform mat4 uMVP; uniform vec3 uRight; uniform vec3 uUp; uniform vec3 uEye;
     uniform float uTime, uNodeScale, uDist;
     varying vec3 vCol; varying vec2 vCorner;
     varying float vArr, vFac, vHit, vPulse, vFog;
     void main() {
       vec3 dCam = uEye - aPos;
       float camLen = length(dCam);
       vec3 toCam = camLen > 0.001 ? dCam / camLen : vec3(0.0, 0.0, 1.0);
       float rad = aSize * uNodeScale;
       vec3 worldPos = aPos + toCam * (rad * 0.45) + (uRight * aCorner.x + uUp * aCorner.y) * rad;
       vec4 cp = uMVP * vec4(worldPos, 1.0);
       gl_Position = cp;
       vCol = aCol;
       vCorner = aCorner;
       vArr = aArr;
       vFac = aFac;
       float dt = uTime - aArr;
       vHit = (aArr >= 0.0 && uTime >= aArr) ? 1.0 : 0.0;
       vPulse = (vHit > 0.5 && dt < 0.75) ? (1.0 - dt / 0.75) : 0.0;
       float depthT = clamp((cp.w - (uDist - 52.0)) / 104.0, 0.0, 1.0);
       vFog = 1.0 - depthT * 0.42;
     }`,
    `uniform float uColorComm, uShowProtected;
     varying vec3 vCol; varying vec2 vCorner;
     varying float vArr, vFac, vHit, vPulse, vFog;
     void main() {
       float r = length(vCorner);
       if (r > 1.0) discard;
       vec3 inactive = mix(vec3(0.56, 0.67, 0.84), vCol, uColorComm);
       if (vArr < -0.5 && uShowProtected > 0.5 && uColorComm < 0.5) {
         inactive = vec3(0.20, 0.86, 0.60);
       }
       vec3 simCol = mix(vec3(0.99, 0.40, 0.52), vec3(0.20, 0.78, 1.00), vFac);
       vec3 active = mix(simCol, mix(vCol, simCol, 0.28), uColorComm * 0.80);
       vec3 baseCol = vHit > 0.5 ? mix(active, vec3(1.0), vPulse * 0.48) : inactive;
       float z = sqrt(max(0.0, 1.0 - r * r));
       vec3 n = vec3(vCorner.x, vCorner.y, z);
       vec3 lightDir = normalize(vec3(-0.35, 0.55, 0.76));
       vec3 halfDir = normalize(lightDir + vec3(0.0, 0.0, 1.0));
       float diff = max(dot(n, lightDir), 0.0);
       float spec = pow(max(dot(n, halfDir), 0.0001), 18.0);
       float rim = smoothstep(0.76, 1.0, r);
       vec3 shaded = baseCol * (0.56 + 0.50 * diff) + vec3(0.26) * spec;
       shaded *= (0.62 + 0.38 * vFog);
       vec3 col = mix(shaded, shaded * 0.24, rim * 0.72);
       gl_FragColor = vec4(col, 1.0);
     }`,
    ["aPos", "aCol", "aCorner", "aArr", "aFac", "aSize"],
    ["uMVP", "uRight", "uUp", "uEye", "uTime", "uNodeScale", "uDist", "uColorComm", "uShowProtected"]
  );

  // 3) Estelas activas de la ola BPA (LINES, respetan toggle Aristas y Opacidad)
  const progWave = makeProg("Wave",
    `attribute vec3 aPos; attribute float aProg, aStart, aJit, aDur, aFac;
     uniform mat4 uMVP; uniform float uTime;
     varying float vLife, vFac;
     void main() {
       gl_Position = uMVP * vec4(aPos, 1.0);
       float t0 = aStart + aJit;
       float loc = (uTime - t0) / max(aDur, 0.1);
       float vis = (loc >= aProg && loc <= 1.35) ? (1.0 - max(0.0, loc - 0.35) / 1.0) : 0.0;
       vLife = clamp(vis, 0.0, 1.0);
       vFac = aFac;
     }`,
    `uniform float uBaseAlpha;
     varying float vLife, vFac;
     void main() {
       if (vLife <= 0.02) discard;
       vec3 c = mix(vec3(1.0, 0.38, 0.50), vec3(0.22, 0.84, 1.0), vFac);
       float gain = clamp(0.08 + uBaseAlpha * 0.55, 0.0, 0.48);
       gl_FragColor = vec4(c, vLife * gain);
     }`,
    ["aPos", "aProg", "aStart", "aJit", "aDur", "aFac"],
    ["uMVP", "uTime", "uBaseAlpha"]
  );

  // 4) Particulas de propagacion (billboards TRIANGLES, cero gl.POINTS)
  const progSpark = makeProg("Spark",
    `attribute vec3 aP0, aP1; attribute vec2 aCorner;
     attribute float aStart, aJit, aDur, aFac;
     uniform mat4 uMVP; uniform vec3 uRight, uUp; uniform float uTime;
     varying vec2 vCorner; varying float vAlpha, vFac;
     void main() {
       float loc = (uTime - (aStart + aJit)) / max(aDur, 0.1);
       float t = clamp(loc, 0.0, 1.0);
       float vis = (loc >= 0.0 && loc <= 1.0) ? sin(t * 3.1415926) : 0.0;
       float rad = vis > 0.01 ? 0.42 : 0.0;
       vec3 pos = mix(aP0, aP1, t) + (uRight * aCorner.x + uUp * aCorner.y) * rad;
       gl_Position = uMVP * vec4(pos, 1.0);
       vCorner = aCorner;
       vAlpha = vis;
       vFac = aFac;
     }`,
    `varying vec2 vCorner; varying float vAlpha, vFac;
     void main() {
       if (vAlpha <= 0.03) discard;
       float r = length(vCorner);
       if (r > 1.0) discard;
       vec3 c = mix(vec3(1.0, 0.82, 0.86), vec3(0.75, 0.96, 1.0), vFac);
       float falloff = 1.0 - smoothstep(0.15, 1.0, r);
       gl_FragColor = vec4(c, vAlpha * 0.85 * falloff);
     }`,
    ["aP0", "aP1", "aCorner", "aStart", "aJit", "aDur", "aFac"],
    ["uMVP", "uRight", "uUp", "uTime"]
  );

  // 5) Balizas de Paciente 0, Escudos y Hover (billboards TRIANGLES, cero gl.POINTS)
  const progBeacon = makeProg("Beacon",
    `attribute vec3 aPos, aCol; attribute vec2 aCorner;
     attribute float aSize, aShape;
     uniform mat4 uMVP; uniform vec3 uRight, uUp;
     varying vec3 vCol; varying vec2 vCorner; varying float vShape;
     void main() {
       vec3 worldPos = aPos + (uRight * aCorner.x + uUp * aCorner.y) * aSize;
       gl_Position = uMVP * vec4(worldPos, 1.0);
       vCol = aCol; vCorner = aCorner; vShape = aShape;
     }`,
    `varying vec3 vCol; varying vec2 vCorner; varying float vShape;
     void main() {
       float r = length(vCorner);
       if (vShape < 0.5) {
         float outer = 1.0 - smoothstep(0.76, 0.98, r);
         float inner = smoothstep(0.50, 0.68, r);
         float ring = outer * inner;
         float core = (1.0 - smoothstep(0.08, 0.42, r)) * 0.68;
         float a = max(ring, core);
         if (a < 0.04) discard;
         gl_FragColor = vec4(vCol, a);
       } else if (vShape < 1.5) {
         vec2 q = abs(vCorner);
         float hex = max(q.x * 0.866025 + q.y * 0.5, q.y);
         float edge = (1.0 - smoothstep(0.76, 0.96, hex)) * smoothstep(0.46, 0.64, hex);
         float fill = (1.0 - smoothstep(0.08, 0.72, hex)) * 0.28;
         float a = max(edge, fill);
         if (a < 0.04) discard;
         gl_FragColor = vec4(vCol, a);
       } else {
         float ring = (1.0 - smoothstep(0.78, 0.98, r)) * smoothstep(0.58, 0.72, r);
         if (ring < 0.04) discard;
         gl_FragColor = vec4(vCol, ring * 0.95);
       }
     }`,
    ["aPos", "aCol", "aCorner", "aSize", "aShape"],
    ["uMVP", "uRight", "uUp"]
  );

  // Buffers estaticos de aristas base
  const be = G3.baseEdges;
  const countBase = be.length;
  const basePosArr = new Float32Array(countBase * 3);
  const baseColArr = new Float32Array(countBase * 3);
  const baseBrArr = new Float32Array(countBase);
  for (let i = 0; i < be.length; i += 2) {
    const u = be[i], v = be[i + 1];
    const br = G3.meta[u][2] !== G3.meta[v][2] ? 1.0 : 0.0;
    const cu = [CCOMM[u * 3], CCOMM[u * 3 + 1], CCOMM[u * 3 + 2]];
    const cv = [CCOMM[v * 3], CCOMM[v * 3 + 1], CCOMM[v * 3 + 2]];
    const avg = [(cu[0] + cv[0]) * 0.5, (cu[1] + cv[1]) * 0.5, (cu[2] + cv[2]) * 0.5];
    for (let k = 0; k < 2; k++) {
      const idx = i + k, nid = k === 0 ? u : v;
      basePosArr[idx * 3] = P[nid * 3]; basePosArr[idx * 3 + 1] = P[nid * 3 + 1]; basePosArr[idx * 3 + 2] = P[nid * 3 + 2];
      baseColArr[idx * 3] = avg[0]; baseColArr[idx * 3 + 1] = avg[1]; baseColArr[idx * 3 + 2] = avg[2];
      baseBrArr[idx] = br;
    }
  }

  // Buffers estaticos de nodos billboard (6 vertices por nodo = 2 triangulos)
  const nVerts = N3 * 6;
  const nPosArr = new Float32Array(nVerts * 3);
  const nColArr = new Float32Array(nVerts * 3);
  const nCornerArr = new Float32Array(nVerts * 2);
  const nSizeArr = new Float32Array(nVerts);
  for (let i = 0; i < N3; i++) {
    const px = P[i * 3], py = P[i * 3 + 1], pz = P[i * 3 + 2];
    const cr = CCOMM[i * 3], cg = CCOMM[i * 3 + 1], cb = CCOMM[i * 3 + 2];
    const sz = nodeSize[i];
    for (let v = 0; v < 6; v++) {
      const o = i * 6 + v;
      nPosArr[o * 3] = px; nPosArr[o * 3 + 1] = py; nPosArr[o * 3 + 2] = pz;
      nColArr[o * 3] = cr; nColArr[o * 3 + 1] = cg; nColArr[o * 3 + 2] = cb;
      nCornerArr[o * 2] = QUAD_CORNERS[v * 2];
      nCornerArr[o * 2 + 1] = QUAD_CORNERS[v * 2 + 1];
      nSizeArr[o] = sz;
    }
  }

  const mkBuf = data => {
    const b = gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER, b);
    gl.bufferData(gl.ARRAY_BUFFER, data, gl.STATIC_DRAW);
    return b;
  };
  const bufBasePos = mkBuf(basePosArr), bufBaseCol = mkBuf(baseColArr), bufBaseBr = mkBuf(baseBrArr);
  const bufNodePos = mkBuf(nPosArr), bufNodeCol = mkBuf(nColArr), bufNodeCorner = mkBuf(nCornerArr), bufNodeSize = mkBuf(nSizeArr);
  const beaconPosBuf = gl.createBuffer(), beaconColBuf = gl.createBuffer(), beaconCornerBuf = gl.createBuffer();
  const beaconSizeBuf = gl.createBuffer(), beaconShapeBuf = gl.createBuffer();

  function createSlot() {
    return {
      nArr: gl.createBuffer(), nFac: gl.createBuffer(),
      wPos: gl.createBuffer(), wProg: gl.createBuffer(), wStart: gl.createBuffer(),
      wJit: gl.createBuffer(), wDur: gl.createBuffer(), wFac: gl.createBuffer(),
      sP0: gl.createBuffer(), sP1: gl.createBuffer(), sCorner: gl.createBuffer(),
      sStart: gl.createBuffer(), sJit: gl.createBuffer(), sDur: gl.createBuffer(), sFac: gl.createBuffer(),
      countW: 0, countS: 0, sim: null,
    };
  }
  function uploadSim(slot, sim) {
    slot.sim = sim;
    const nArr = new Float32Array(nVerts);
    const nFac = new Float32Array(nVerts);
    for (let i = 0; i < N3; i++) {
      const a = sim.arrF[i], f = sim.fac[i], o = i * 6;
      nArr[o] = nArr[o + 1] = nArr[o + 2] = nArr[o + 3] = nArr[o + 4] = nArr[o + 5] = a;
      nFac[o] = nFac[o + 1] = nFac[o + 2] = nFac[o + 3] = nFac[o + 4] = nFac[o + 5] = f;
    }
    const up = (b, a) => { gl.bindBuffer(gl.ARRAY_BUFFER, b); gl.bufferData(gl.ARRAY_BUFFER, a, gl.DYNAMIC_DRAW); };
    up(slot.nArr, nArr);
    up(slot.nFac, nFac);

    const m = sim.edges.length;
    slot.countW = m * 2;
    slot.countS = m * 6;
    if (m === 0) return;

    const wPos = new Float32Array(m * 6), wProg = new Float32Array(m * 2);
    const wStart = new Float32Array(m * 2), wJit = new Float32Array(m * 2), wDur = new Float32Array(m * 2), wFac = new Float32Array(m * 2);
    const sP0 = new Float32Array(m * 18), sP1 = new Float32Array(m * 18), sCorner = new Float32Array(m * 12);
    const sStart = new Float32Array(m * 6), sJit = new Float32Array(m * 6), sDur = new Float32Array(m * 6), sFac = new Float32Array(m * 6);

    for (let i = 0; i < m; i++) {
      const [u, v, st, f] = sim.edges[i];
      const jit = hash01(i, 77) * 0.25, dur = 0.72;
      const ux = P[u * 3], uy = P[u * 3 + 1], uz = P[u * 3 + 2];
      const vx = P[v * 3], vy = P[v * 3 + 1], vz = P[v * 3 + 2];

      wPos[i * 6] = ux; wPos[i * 6 + 1] = uy; wPos[i * 6 + 2] = uz;
      wPos[i * 6 + 3] = vx; wPos[i * 6 + 4] = vy; wPos[i * 6 + 5] = vz;
      wProg[i * 2] = 0; wProg[i * 2 + 1] = 1;
      wStart[i * 2] = wStart[i * 2 + 1] = st;
      wJit[i * 2] = wJit[i * 2 + 1] = jit;
      wDur[i * 2] = wDur[i * 2 + 1] = dur;
      wFac[i * 2] = wFac[i * 2 + 1] = f;

      for (let k = 0; k < 6; k++) {
        const o = i * 6 + k;
        sP0[o * 3] = ux; sP0[o * 3 + 1] = uy; sP0[o * 3 + 2] = uz;
        sP1[o * 3] = vx; sP1[o * 3 + 1] = vy; sP1[o * 3 + 2] = vz;
        sCorner[o * 2] = QUAD_CORNERS[k * 2];
        sCorner[o * 2 + 1] = QUAD_CORNERS[k * 2 + 1];
        sStart[o] = st; sJit[o] = jit; sDur[o] = dur; sFac[o] = f;
      }
    }
    up(slot.wPos, wPos); up(slot.wProg, wProg); up(slot.wStart, wStart); up(slot.wJit, wJit); up(slot.wDur, wDur); up(slot.wFac, wFac);
    up(slot.sP0, sP0); up(slot.sP1, sP1); up(slot.sCorner, sCorner); up(slot.sStart, sStart); up(slot.sJit, sJit); up(slot.sDur, sDur); up(slot.sFac, sFac);
  }

  const slotL = createSlot(), slotR = createSlot();
  const modeNames = {
    normal: "Sin intervención", aleat: "Aleatorio", hubs: "Hubs",
    tarjan: "Tarjan", dinamico: "Tarjan dinámico (p2)",
    guerra1: "Guerra Info (r=1)", guerra2: "Guerra Info (r=2)", custom: "Tu defensa",
  };

  let modeLeft = "tarjan", modeRight = "normal";
  let patientZero = G3.patientZeroIdx;
  let activeShields = new Set(G3.tarjanIds);
  let clickTool = "shield";
  let splitMode = false, colorComm = false, autoRotate = true, showNodes = true, showEdges = true;
  let baseAlpha = 0.24, nodeScale = 1.00;
  let playing = true, speed = 0.52, simTime = 0.0, maxTime = 7.0;
  let hoveredIdx = -1, focusIdx = -1, focusUntil = 0;
  let baselineReached = N3, leftComps = 1, rightComps = 1;

  const selLeft = document.getElementById("selLeft");
  const selRight = document.getElementById("selRight");
  const labShell = document.getElementById("labShell");
  const labTimeline = document.getElementById("labTimeline");
  const labPlayBtn = document.getElementById("labPlayBtn");
  const labToast = document.getElementById("labToast");
  const splitTagL = document.getElementById("splitTagL");
  const splitTagR = document.getElementById("splitTagR");

  function shieldsForPreset(mk) {
    if (mk === "tarjan" || mk === "dinamico") return new Set(G3.tarjanIds);
    if (mk === "hubs") return new Set(G3.hubIds);
    if (mk === "aleat") return new Set(G3.aleatIds);
    if (mk === "custom") return new Set(activeShields);
    return new Set();
  }
  function computeSimForMode(mk, shieldSet) {
    const blocked = makeBlocked(shieldSet);
    if (mk === "dinamico") return runBFSJS(patientZero, blocked, 2, 42);
    if (mk === "guerra1") return runGuerraJS(patientZero, G3.topHub, 1, blocked, 42);
    if (mk === "guerra2") return runGuerraJS(patientZero, G3.topHub, 2, blocked, 42);
    return runBFSJS(patientZero, blocked, 0, 42);
  }
  function refreshBaseline() { baselineReached = runBFSJS(patientZero, new Uint8Array(N3), 0, 42).reached; }
  function syncMaxTime() {
    const mL = slotL.sim ? slotL.sim.maxArr : 1;
    const mR = (splitMode && slotR.sim) ? slotR.sim.maxArr : 0;
    maxTime = Math.max(mL, mR, 1.5) + 0.5;
    labTimeline.max = maxTime.toFixed(2);
    if (simTime > maxTime) simTime = maxTime;
  }
  function countLE(arr, t) {
    let lo = 0, hi = arr.length;
    while (lo < hi) { const mid = (lo + hi) >> 1; if (arr[mid] <= t) lo = mid + 1; else hi = mid; }
    return lo;
  }
  let toastTimer = null;
  function showToast(msg) {
    labToast.textContent = msg; labToast.style.display = "block";
    clearTimeout(toastTimer);
    toastTimer = setTimeout(() => { labToast.style.display = "none"; }, 2600);
  }

  function updateHUD() {
    const sim = slotL.sim; if (!sim) return;
    document.getElementById("labStepLbl").textContent = `Paso ${Math.min(simTime, maxTime).toFixed(1)}`;
    labTimeline.value = simTime.toFixed(2);
    document.getElementById("lkSh").textContent = fmt(activeShields.size);
    document.getElementById("lkP0").textContent = `escudos · P0: ${G3.meta[patientZero][0]}`;
    document.getElementById("lkCo").textContent = fmt(leftComps);

    const c1 = countLE(sim.sorted1, simTime);
    const isG = modeLeft.startsWith("guerra");
    const lk1 = document.getElementById("lk1"), lk1s = document.getElementById("lk1s");
    const lk2 = document.getElementById("lk2"), lk2s = document.getElementById("lk2s");

    if (isG) {
      const c2 = countLE(sim.sorted2, simTime);
      lk1.textContent = fmt(c1); lk1.style.color = "var(--rose)"; lk1s.textContent = "Fake News";
      lk2.textContent = fmt(c2); lk2.style.color = "var(--accent)"; lk2s.textContent = "Desmentido";
    } else {
      lk1.textContent = fmt(c1); lk1.style.color = "var(--rose)";
      lk1s.textContent = `${(c1 / N3 * 100).toFixed(1)}% alcanzados`;
      if (activeShields.size > 0) {
        lk2.textContent = fmt(Math.max(0, baselineReached - sim.reached));
        lk2.style.color = "var(--emerald)"; lk2s.textContent = "salvados";
      } else {
        lk2.textContent = fmt(N3 - c1);
        lk2.style.color = "var(--emerald)"; lk2s.textContent = "sin alcanzar";
      }
    }
    if (splitMode && slotR.sim) {
      const cr1 = countLE(slotR.sim.sorted1, simTime), cr2 = countLE(slotR.sim.sorted2, simTime);
      splitTagL.textContent = isG
        ? `${modeNames[modeLeft]} · Fake ${fmt(c1)} vs Desm ${fmt(countLE(sim.sorted2, simTime))}`
        : `${modeNames[modeLeft]} · ${fmt(c1)} alc. (${(c1 / N3 * 100).toFixed(1)}%) · ${leftComps} islas`;
      splitTagR.textContent = modeRight.startsWith("guerra")
        ? `${modeNames[modeRight]} · Fake ${fmt(cr1)} vs Desm ${fmt(cr2)}`
        : `${modeNames[modeRight]} · ${fmt(cr1)} alc. (${(cr1 / N3 * 100).toFixed(1)}%) · ${rightComps} islas`;
    }
  }

  function rebuildLeft() {
    leftComps = countComponentsJS(makeBlocked(activeShields));
    uploadSim(slotL, computeSimForMode(modeLeft, activeShields));
    syncMaxTime(); updateHUD();
  }
  function rebuildRight() {
    const rShields = shieldsForPreset(modeRight);
    rightComps = countComponentsJS(makeBlocked(rShields));
    uploadSim(slotR, computeSimForMode(modeRight, rShields));
    syncMaxTime(); updateHUD();
  }

  selLeft.onchange = e => {
    modeLeft = e.target.value;
    if (modeLeft !== "custom") activeShields = shieldsForPreset(modeLeft);
    rebuildLeft(); showToast(`Modo: ${modeNames[modeLeft]} (${activeShields.size} escudos)`);
  };
  selRight.onchange = e => { modeRight = e.target.value; rebuildRight(); };

  const btnToolShield = document.getElementById("toolShield");
  const btnToolOrigin = document.getElementById("toolOrigin");
  btnToolShield.onclick = () => { clickTool = "shield"; btnToolShield.classList.add("active-shield"); btnToolOrigin.classList.remove("active-origin"); };
  btnToolOrigin.onclick = () => { clickTool = "origin"; btnToolOrigin.classList.add("active-origin"); btnToolShield.classList.remove("active-shield"); };

  document.getElementById("btnPresetTarjan").onclick = () => {
    activeShields = new Set(G3.tarjanIds);
    if (!modeLeft.startsWith("guerra") && modeLeft !== "dinamico") { modeLeft = "tarjan"; selLeft.value = "tarjan"; }
    rebuildLeft(); showToast(`🛡 ${activeShields.size} escudos de Tarjan aplicados · ${leftComps} islas (BPP)`);
  };
  document.getElementById("btnPresetHubs").onclick = () => {
    activeShields = new Set(G3.hubIds);
    if (!modeLeft.startsWith("guerra") && modeLeft !== "dinamico") { modeLeft = "hubs"; selLeft.value = "hubs"; }
    rebuildLeft(); showToast(`🟣 ${activeShields.size} escudos Hubs aplicados · ${leftComps} islas (BPP)`);
  };
  document.getElementById("btnClearShields").onclick = () => {
    activeShields.clear();
    if (!modeLeft.startsWith("guerra") && modeLeft !== "dinamico") { modeLeft = "normal"; selLeft.value = "normal"; }
    rebuildLeft(); showToast(`Escudos eliminados · ${leftComps} islas (BPP)`);
  };

  document.getElementById("btnSplit").onclick = e => {
    splitMode = !splitMode; e.target.classList.toggle("on", splitMode);
    document.getElementById("labLblL").textContent = splitMode ? "Izquierda" : "Escenario";
    document.getElementById("labRightWrap").style.display = splitMode ? "block" : "none";
    document.getElementById("labSplitLine").style.display = splitMode ? "block" : "none";
    splitTagL.style.display = splitMode ? "block" : "none";
    splitTagR.style.display = splitMode ? "block" : "none";
    tDist = splitMode ? 148 : 108;
    if (splitMode) rebuildRight(); else { syncMaxTime(); updateHUD(); }
  };
  document.getElementById("btnComm").onclick = e => {
    colorComm = !colorComm; e.target.classList.toggle("on", colorComm);
    showToast(colorComm ? "Colores de comunidad activados" : "Colores de simulación activados");
  };
  document.getElementById("btnNodes").onclick = e => { showNodes = !showNodes; e.target.classList.toggle("on", showNodes); };
  document.getElementById("btnEdges").onclick = e => { showEdges = !showEdges; e.target.classList.toggle("on", showEdges); };
  document.getElementById("btnRotate").onclick = e => { autoRotate = !autoRotate; e.target.classList.toggle("on", autoRotate); };
  document.getElementById("btnResetCam").onclick = () => { tYaw = 0.45; tPitch = 0.24; tDist = splitMode ? 148 : 108; tTarget = [0, 0, 0]; };

  const nodeScaleEl = document.getElementById("nodeScale");
  const edgeOpacityEl = document.getElementById("edgeOpacity");
  nodeScaleEl.oninput = e => {
    nodeScale = parseFloat(e.target.value);
    document.getElementById("valNodeScale").textContent = nodeScale.toFixed(2);
  };
  edgeOpacityEl.oninput = e => {
    baseAlpha = parseFloat(e.target.value);
    document.getElementById("valEdgeOpacity").textContent = baseAlpha.toFixed(2);
  };

  const btnExpand = document.getElementById("btnExpand3D");
  function toggleExpand(force) {
    const exp = typeof force === "boolean" ? force : !labShell.classList.contains("expanded");
    labShell.classList.toggle("expanded", exp);
    btnExpand.textContent = exp ? "✕ Salir pantalla completa" : "⛶ Pantalla completa";
    resize(); setTimeout(resize, 60);
  }
  btnExpand.onclick = () => toggleExpand();
  window.addEventListener("keydown", e => { if (e.key === "Escape" && labShell.classList.contains("expanded")) toggleExpand(false); });

  labPlayBtn.onclick = () => {
    if (!playing && simTime >= maxTime - 0.01) simTime = 0;
    playing = !playing; labPlayBtn.textContent = playing ? "⏸ Pausa" : "▶ Play";
  };
  document.getElementById("labRestartBtn").onclick = () => { simTime = 0; playing = true; labPlayBtn.textContent = "⏸ Pausa"; };
  labTimeline.oninput = e => { simTime = parseFloat(e.target.value); playing = false; labPlayBtn.textContent = "▶ Play"; updateHUD(); };
  document.getElementById("labSpeed").onchange = e => { speed = parseFloat(e.target.value); };

  const norm3 = v => { const l = Math.hypot(v[0], v[1], v[2]) || 1; return [v[0] / l, v[1] / l, v[2] / l]; };
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const persp = (fov, aspect, near, far) => {
    const f = 1 / Math.tan(fov / 2), nf = 1 / (near - far);
    return new Float32Array([f / aspect, 0, 0, 0, 0, f, 0, 0, 0, 0, (far + near) * nf, -1, 0, 0, 2 * far * near * nf, 0]);
  };
  const lookAtBasis = (eye, tgt) => {
    const z = norm3([eye[0] - tgt[0], eye[1] - tgt[1], eye[2] - tgt[2]]);
    const x = norm3(cross([0, 1, 0], z)), y = cross(z, x);
    const view = new Float32Array([
      x[0], y[0], z[0], 0, x[1], y[1], z[1], 0, x[2], y[2], z[2], 0,
      -(x[0] * eye[0] + x[1] * eye[1] + x[2] * eye[2]),
      -(y[0] * eye[0] + y[1] * eye[1] + y[2] * eye[2]),
      -(z[0] * eye[0] + z[1] * eye[1] + z[2] * eye[2]), 1
    ]);
    return { view, right: x, up: y };
  };
  const mul4 = (a, b) => {
    const o = new Float32Array(16);
    for (let c = 0; c < 4; c++) for (let r = 0; r < 4; r++)
      o[c * 4 + r] = a[r] * b[c * 4] + a[4 + r] * b[c * 4 + 1] + a[8 + r] * b[c * 4 + 2] + a[12 + r] * b[c * 4 + 3];
    return o;
  };

  let yaw = 0.45, pitch = 0.24, dist = 108.0, tYaw = yaw, tPitch = pitch, tDist = dist;
  let target = [0, 0, 0], tTarget = [0, 0, 0];
  let mvpL = null, mvpR = null, viewW = 800, viewH = 560, dpr = 1;

  function resize() {
    dpr = Math.min(window.devicePixelRatio || 1, 2);
    viewW = Math.max(1, stage.clientWidth);
    viewH = Math.max(1, stage.clientHeight);
    canvas.width = Math.floor(viewW * dpr);
    canvas.height = Math.floor(viewH * dpr);
  }
  resize();
  if (typeof ResizeObserver !== "undefined") new ResizeObserver(resize).observe(stage);
  window.addEventListener("resize", resize);

  let dragging = false, panMode = false, moved = false, downX = 0, downY = 0, lx = 0, ly = 0;
  function pickNode(clientX, clientY) {
    const rect = canvas.getBoundingClientRect();
    const mx = clientX - rect.left, my = clientY - rect.top;
    const isLeft = !splitMode || mx < viewW * 0.5;
    const m = isLeft ? mvpL : mvpR; if (!m) return -1;
    const vpX = isLeft ? 0 : viewW * 0.5, vpW = splitMode ? viewW * 0.5 : viewW;
    let best = -1, bestScore = 1e9;
    for (let i = 0; i < N3; i++) {
      const px = P[i * 3], py = P[i * 3 + 1], pz = P[i * 3 + 2];
      const cw = m[3] * px + m[7] * py + m[11] * pz + m[15];
      if (cw <= 0.5) continue;
      const sx = vpX + ((m[0] * px + m[4] * py + m[8] * pz + m[12]) / cw * 0.5 + 0.5) * vpW;
      const sy = (0.5 - (m[1] * px + m[5] * py + m[9] * pz + m[13]) / cw * 0.5) * viewH;
      const d2 = (sx - mx) ** 2 + (sy - my) ** 2;
      const hitPx = Math.max(12, Math.min(28, (nodeSize[i] * nodeScale * viewH) / (cw * 0.893) + 5));
      if (d2 < hitPx * hitPx) {
        const bonus = (i === patientZero || activeShields.has(i)) ? -60 : 0;
        const score = d2 + cw * 0.08 + bonus;
        if (score < bestScore) { bestScore = score; best = i; }
      }
    }
    return best;
  }
  function handleNodeClick(idx) {
    const id = G3.meta[idx][0];
    if (clickTool === "origin") {
      patientZero = idx; refreshBaseline(); rebuildLeft(); if (splitMode) rebuildRight();
      simTime = 0; playing = true; labPlayBtn.textContent = "⏸ Pausa";
      showToast(`🎯 Paciente cero movido a ID ${id} (${fmt(G3.meta[idx][1])} amigos)`);
      return;
    }
    const prevComps = leftComps, prevReached = slotL.sim ? slotL.sim.reached : N3;
    const removed = activeShields.has(idx);
    if (removed) activeShields.delete(idx); else activeShields.add(idx);
    if (!modeLeft.startsWith("guerra") && modeLeft !== "dinamico") { modeLeft = "custom"; selLeft.value = "custom"; }
    const wasAtEnd = simTime >= maxTime - 0.65;
    rebuildLeft(); if (wasAtEnd) simTime = maxTime;
    const dComp = leftComps - prevComps, dSaved = prevReached - slotL.sim.reached;
    showToast((removed ? `Escudo quitado de ID ${id}` : `🛡 Escudo puesto en ID ${id}`) +
      (modeLeft.startsWith("guerra") ? ` · Escudos: ${activeShields.size}`
       : ` · Islas BPP: ${prevComps} → ${leftComps}${dComp !== 0 ? ` (${dComp > 0 ? "+" : ""}${dComp})` : ""} · ${dSaved >= 0 ? `Salvados: +${dSaved}` : `Expuestos: +${-dSaved}`}`));
  }

  canvas.addEventListener("pointerdown", e => {
    dragging = true; moved = false; panMode = e.shiftKey || e.button === 2;
    downX = lx = e.clientX; downY = ly = e.clientY;
    canvas.classList.add("grabbing"); hideTip(); canvas.setPointerCapture(e.pointerId);
  });
  canvas.addEventListener("pointermove", e => {
    if (dragging) {
      const dx = e.clientX - lx, dy = e.clientY - ly;
      if (Math.hypot(e.clientX - downX, e.clientY - downY) > 5) {
        moved = true;
        if (!panMode && autoRotate) { autoRotate = false; document.getElementById("btnRotate").classList.remove("on"); }
      }
      lx = e.clientX; ly = e.clientY;
      if (moved) {
        if (panMode) {
          const s = dist * 0.0014;
          tTarget[0] -= dx * s * Math.cos(yaw); tTarget[2] += dx * s * Math.sin(yaw); tTarget[1] += dy * s;
        } else {
          tYaw -= dx * 0.0055; tPitch = Math.max(-1.42, Math.min(1.42, tPitch + dy * 0.0055));
        }
      }
      return;
    }
    hoveredIdx = pickNode(e.clientX, e.clientY);
    if (hoveredIdx >= 0) {
      const [id, deg, comm, isTj, isHub] = G3.meta[hoveredIdx];
      const shielded = activeShields.has(hoveredIdx);
      const roles = [];
      if (hoveredIdx === patientZero) roles.push("Paciente cero");
      if (hoveredIdx === G3.topHub) roles.push("Hub Desmentido");
      if (isTj) roles.push("Tarjan"); if (isHub) roles.push("Top Hub"); if (shielded) roles.push("🛡 Escudado");
      const sVal = slotL.sim ? slotL.sim.step[hoveredIdx] : -1;
      showTip(
        `<div style="font-weight:800;margin-bottom:3px">ID ${id} · ${roles.length ? roles.join(" · ") : "Usuario"}</div>` +
        `<div class="tip-row"><span>Amigos / Com.</span><b>${fmt(deg)} · C${comm}</b></div>` +
        `<div class="tip-row"><span>Estado BPA</span><b>${sVal < 0 ? (shielded ? "Bloqueado" : "Protegido") : `Paso ${sVal}`}</b></div>` +
        `<div style="margin-top:4px;color:#7dd3fc;font-size:11px;font-weight:700">${clickTool === "shield" ? (shielded ? "Clic para quitar escudo" : "Clic para poner escudo 🛡") : "Clic para mover Paciente 0 🎯"}</div>`,
        e.clientX, e.clientY
      );
    } else hideTip();
  });
  canvas.addEventListener("pointerup", e => {
    canvas.classList.remove("grabbing");
    if (dragging && !moved && !panMode) { const idx = pickNode(e.clientX, e.clientY); if (idx >= 0) handleNodeClick(idx); }
    dragging = false;
  });
  canvas.addEventListener("pointerleave", () => { dragging = false; hoveredIdx = -1; hideTip(); canvas.classList.remove("grabbing"); });
  canvas.addEventListener("contextmenu", e => e.preventDefault());
  canvas.addEventListener("dblclick", () => { tYaw = 0.45; tPitch = 0.24; tDist = splitMode ? 148 : 108; tTarget = [0, 0, 0]; });
  canvas.addEventListener("wheel", e => { e.preventDefault(); tDist = Math.max(14, Math.min(270, tDist * (1 + e.deltaY * 0.0011))); }, { passive: false });

  function drawBeacons(mvp, right, up, shieldSet, modeKey, nowMs) {
    const bp = [], bc = [], bcor = [], bs = [], bsh = [];
    const pulse = 0.5 + 0.5 * Math.sin(nowMs * 0.0042);
    const pushQuad = (idx, r, g, b, rad, shape) => {
      const px = P[idx * 3], py = P[idx * 3 + 1], pz = P[idx * 3 + 2];
      for (let k = 0; k < 6; k++) {
        bp.push(px, py, pz);
        bc.push(r, g, b);
        bcor.push(QUAD_CORNERS[k * 2], QUAD_CORNERS[k * 2 + 1]);
        bs.push(rad);
        bsh.push(shape);
      }
    };
    const baseScale = Math.max(0.75, Math.min(1.65, nodeScale));
    for (const idx of shieldSet) {
      const rad = nodeSize[idx] * baseScale * 1.48 + 0.62 + 0.16 * pulse;
      if (tarjanSet.has(idx)) pushQuad(idx, 0.12, 0.90, 1.0, rad, 1.0);
      else if (hubSet.has(idx)) pushQuad(idx, 0.84, 0.44, 1.0, rad, 1.0);
      else if (modeKey === "aleat" && aleatSet.has(idx)) pushQuad(idx, 0.76, 0.82, 0.90, rad, 1.0);
      else pushQuad(idx, 1.0, 0.82, 0.24, rad + 0.12, 1.0);
    }
    pushQuad(patientZero, 1.0, 0.90, 0.45, nodeSize[patientZero] * baseScale * 1.65 + 0.75 + 0.22 * pulse, 0.0);
    if (modeKey.startsWith("guerra")) {
      pushQuad(G3.topHub, 0.14, 0.90, 1.0, nodeSize[G3.topHub] * baseScale * 1.72 + 0.82 + 0.24 * pulse, 0.0);
    }
    if (hoveredIdx >= 0) {
      pushQuad(hoveredIdx, 1.0, 1.0, 1.0, nodeSize[hoveredIdx] * nodeScale * 1.45 + 0.9, 2.0);
    }
    if (focusIdx >= 0 && nowMs < focusUntil) {
      pushQuad(focusIdx, 1.0, 0.96, 0.55, nodeSize[focusIdx] * nodeScale * 1.85 + 1.2 + 0.4 * pulse, 2.0);
    }
    if (bs.length === 0) return;

    gl.disable(gl.DEPTH_TEST);
    gl.depthMask(false);
    gl.enable(gl.BLEND);
    gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);

    gl.useProgram(progBeacon.p);
    gl.uniformMatrix4fv(progBeacon.u.uMVP, false, mvp);
    gl.uniform3fv(progBeacon.u.uRight, right);
    gl.uniform3fv(progBeacon.u.uUp, up);
    gl.bindBuffer(gl.ARRAY_BUFFER, beaconPosBuf); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(bp), gl.DYNAMIC_DRAW);
    gl.enableVertexAttribArray(0); gl.vertexAttribPointer(0, 3, gl.FLOAT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, beaconColBuf); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(bc), gl.DYNAMIC_DRAW);
    gl.enableVertexAttribArray(1); gl.vertexAttribPointer(1, 3, gl.FLOAT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, beaconCornerBuf); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(bcor), gl.DYNAMIC_DRAW);
    gl.enableVertexAttribArray(2); gl.vertexAttribPointer(2, 2, gl.FLOAT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, beaconSizeBuf); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(bs), gl.DYNAMIC_DRAW);
    gl.enableVertexAttribArray(3); gl.vertexAttribPointer(3, 1, gl.FLOAT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, beaconShapeBuf); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(bsh), gl.DYNAMIC_DRAW);
    gl.enableVertexAttribArray(4); gl.vertexAttribPointer(4, 1, gl.FLOAT, false, 0, 0);
    gl.drawArrays(gl.TRIANGLES, 0, bs.length);
    disAll(5);
  }

  function renderViewport(slot, modeKey, shieldSet, eye, vpX, vpY, vpW, vpH, nowMs) {
    gl.enable(gl.SCISSOR_TEST); gl.scissor(vpX, vpY, vpW, vpH); gl.viewport(vpX, vpY, vpW, vpH);
    const { view, right, up } = lookAtBasis(eye, target);
    const mvp = mul4(persp(0.84, vpW / Math.max(vpH, 1), 0.5, 680), view);
    const uComm = colorComm ? 1.0 : 0.0;

    // 1) Nodos como esferas billboard opacas con DEPTH_TEST real
    if (showNodes) {
      gl.enable(gl.DEPTH_TEST);
      gl.depthMask(true);
      gl.disable(gl.BLEND);
      gl.useProgram(progNode.p);
      gl.uniformMatrix4fv(progNode.u.uMVP, false, mvp);
      gl.uniform3fv(progNode.u.uRight, right);
      gl.uniform3fv(progNode.u.uUp, up);
      gl.uniform3fv(progNode.u.uEye, eye);
      gl.uniform1f(progNode.u.uTime, simTime);
      gl.uniform1f(progNode.u.uNodeScale, nodeScale);
      gl.uniform1f(progNode.u.uDist, dist);
      gl.uniform1f(progNode.u.uColorComm, uComm);
      gl.uniform1f(progNode.u.uShowProtected, (shieldSet.size > 0 && !modeKey.startsWith("guerra")) ? 1.0 : 0.0);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufNodePos); gl.enableVertexAttribArray(0); gl.vertexAttribPointer(0, 3, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufNodeCol); gl.enableVertexAttribArray(1); gl.vertexAttribPointer(1, 3, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufNodeCorner); gl.enableVertexAttribArray(2); gl.vertexAttribPointer(2, 2, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ARRAY_BUFFER, slot.nArr); gl.enableVertexAttribArray(3); gl.vertexAttribPointer(3, 1, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ARRAY_BUFFER, slot.nFac); gl.enableVertexAttribArray(4); gl.vertexAttribPointer(4, 1, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufNodeSize); gl.enableVertexAttribArray(5); gl.vertexAttribPointer(5, 1, gl.FLOAT, false, 0, 0);
      gl.drawArrays(gl.TRIANGLES, 0, nVerts);
      disAll(6);
    }

    // 2) Aristas base (respetan profundidad de nodos y blending normal sin quemar a blanco)
    gl.enable(gl.DEPTH_TEST);
    gl.depthMask(false);
    gl.enable(gl.BLEND);
    gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);

    if (showEdges && baseAlpha > 0.005) {
      gl.useProgram(progBase.p);
      gl.uniformMatrix4fv(progBase.u.uMVP, false, mvp);
      gl.uniform1f(progBase.u.uBaseAlpha, baseAlpha);
      gl.uniform1f(progBase.u.uColorComm, uComm);
      gl.uniform1f(progBase.u.uDist, dist);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufBasePos); gl.enableVertexAttribArray(0); gl.vertexAttribPointer(0, 3, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufBaseCol); gl.enableVertexAttribArray(1); gl.vertexAttribPointer(1, 3, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufBaseBr); gl.enableVertexAttribArray(2); gl.vertexAttribPointer(2, 1, gl.FLOAT, false, 0, 0);
      gl.drawArrays(gl.LINES, 0, countBase);
      disAll(3);
    }

    // 3) Estelas activas de la ola BPA (respetan Aristas y Opacidad de aristas)
    if (showEdges && baseAlpha > 0.005 && slot.countW > 0) {
      gl.useProgram(progWave.p);
      gl.uniformMatrix4fv(progWave.u.uMVP, false, mvp);
      gl.uniform1f(progWave.u.uTime, simTime);
      gl.uniform1f(progWave.u.uBaseAlpha, baseAlpha);
      gl.bindBuffer(gl.ARRAY_BUFFER, slot.wPos); gl.enableVertexAttribArray(0); gl.vertexAttribPointer(0, 3, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ARRAY_BUFFER, slot.wProg); gl.enableVertexAttribArray(1); gl.vertexAttribPointer(1, 1, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ARRAY_BUFFER, slot.wStart); gl.enableVertexAttribArray(2); gl.vertexAttribPointer(2, 1, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ARRAY_BUFFER, slot.wJit); gl.enableVertexAttribArray(3); gl.vertexAttribPointer(3, 1, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ARRAY_BUFFER, slot.wDur); gl.enableVertexAttribArray(4); gl.vertexAttribPointer(4, 1, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ARRAY_BUFFER, slot.wFac); gl.enableVertexAttribArray(5); gl.vertexAttribPointer(5, 1, gl.FLOAT, false, 0, 0);
      gl.drawArrays(gl.LINES, 0, slot.countW);
      disAll(6);
    }

    // 4) Particulas de propagacion (billboards TRIANGLES)
    if (slot.countS > 0 && simTime < maxTime + 0.1) {
      gl.useProgram(progSpark.p);
      gl.uniformMatrix4fv(progSpark.u.uMVP, false, mvp);
      gl.uniform3fv(progSpark.u.uRight, right);
      gl.uniform3fv(progSpark.u.uUp, up);
      gl.uniform1f(progSpark.u.uTime, simTime);
      gl.bindBuffer(gl.ARRAY_BUFFER, slot.sP0); gl.enableVertexAttribArray(0); gl.vertexAttribPointer(0, 3, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ARRAY_BUFFER, slot.sP1); gl.enableVertexAttribArray(1); gl.vertexAttribPointer(1, 3, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ARRAY_BUFFER, slot.sCorner); gl.enableVertexAttribArray(2); gl.vertexAttribPointer(2, 2, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ARRAY_BUFFER, slot.sStart); gl.enableVertexAttribArray(3); gl.vertexAttribPointer(3, 1, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ARRAY_BUFFER, slot.sJit); gl.enableVertexAttribArray(4); gl.vertexAttribPointer(4, 1, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ARRAY_BUFFER, slot.sDur); gl.enableVertexAttribArray(5); gl.vertexAttribPointer(5, 1, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ARRAY_BUFFER, slot.sFac); gl.enableVertexAttribArray(6); gl.vertexAttribPointer(6, 1, gl.FLOAT, false, 0, 0);
      gl.drawArrays(gl.TRIANGLES, 0, slot.countS);
      disAll(7);
    }

    // 5) Balizas siempre visibles (Paciente 0 y escudos)
    drawBeacons(mvp, right, up, shieldSet, modeKey, nowMs);
    return mvp;
  }

  refreshBaseline();
  rebuildLeft();
  rebuildRight();

  gl.clearColor(0.031, 0.063, 0.125, 1.0);

  let lastTs = performance.now();
  function frame(ts) {
    const dt = Math.min((ts - lastTs) / 1000, 0.05);
    lastTs = ts;

    const wantDpr = Math.min(window.devicePixelRatio || 1, 2);
    const wantW = Math.floor(Math.max(1, stage.clientWidth) * wantDpr);
    const wantH = Math.floor(Math.max(1, stage.clientHeight) * wantDpr);
    if (canvas.width !== wantW || canvas.height !== wantH) resize();

    if (playing) {
      simTime += dt * speed;
      if (simTime >= maxTime) { simTime = maxTime; playing = false; labPlayBtn.textContent = "▶ Play"; }
      updateHUD();
    }
    if (autoRotate && !dragging) tYaw += dt * 0.065;
    yaw += (tYaw - yaw) * 0.12;
    pitch += (tPitch - pitch) * 0.12;
    dist += (tDist - dist) * 0.12;
    for (let i = 0; i < 3; i++) target[i] += (tTarget[i] - target[i]) * 0.14;

    const cp = Math.cos(pitch), sp = Math.sin(pitch);
    const eye = [target[0] + dist * cp * Math.sin(yaw), target[1] + dist * sp, target[2] + dist * cp * Math.cos(yaw)];

    gl.disable(gl.SCISSOR_TEST);
    gl.depthMask(true);
    gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
    if (splitMode) {
      const half = Math.floor(canvas.width * 0.5);
      mvpL = renderViewport(slotL, modeLeft, activeShields, eye, 0, 0, half, canvas.height, ts);
      mvpR = renderViewport(slotR, modeRight, shieldsForPreset(modeRight), eye, half, 0, canvas.width - half, canvas.height, ts);
    } else {
      mvpL = renderViewport(slotL, modeLeft, activeShields, eye, 0, 0, canvas.width, canvas.height, ts);
      mvpR = mvpL;
    }
    requestAnimationFrame(frame);
  }
  requestAnimationFrame(frame);
})();
</script>
</body>
</html>
"""


def main():
    print("1/4 Cargando resultados exportados por C++...")
    metrics = {r["clave"]: int(r["valor"]) for r in load_csv_dicts("results/metricas.csv")}
    prop = [{k: int(v) for k, v in r.items()} for r in load_csv_dicts("results/propagacion.csv")]
    war = [{k: int(v) for k, v in r.items()} for r in load_csv_dicts("results/guerra_info.csv")]
    barrido_k = [
        {k: int(v) for k, v in r.items()}
        for r in load_csv_dicts("results/barrido_k.csv")
    ]

    nodos_by_id = {}
    for r in load_csv_dicts("results/nodos_bfs.csv"):
        rec = {k: int(v) for k, v in r.items()}
        nodos_by_id[rec["nodo"]] = rec

    print("2/4 Cargando grafo y detectando comunidades...")
    nodes, adj = load_edgelist("data/facebook_combined.txt")
    id_to_idx = {u: i for i, u in enumerate(nodes)}
    p0 = metrics["paciente_cero"]
    top_hub = metrics["hub_principal"]

    comms, node_comm, algo_name = detect_communities(nodes, adj, seed=42)
    meta_graph = build_metagraph_data(nodes, adj, comms, node_comm, nodos_by_id, algo_name)
    radial = {
        "normal": build_radial_snapshot(nodes, adj, node_comm, nodos_by_id, p0, "dist_normal"),
        "tarjan": build_radial_snapshot(nodes, adj, node_comm, nodos_by_id, p0, "dist_tarjan", "es_tarjan"),
    }

    print("3/4 Calculando layout 3D por comunidades y compresion CSR...")
    positions = compute_hierarchical_3d_layout(nodes, adj, comms, node_comm, seed=42)
    base_edges = build_base_edges(nodes, adj, node_comm, nodos_by_id, id_to_idx)

    adj_offsets = [0]
    adj_delta = []
    pos_flat, comm_col_flat, meta = [], [], []
    tarjan_ids, hub_ids, aleat_ids = [], [], []

    for u in nodes:
        nbrs = sorted(id_to_idx[v] for v in adj[u])
        prev = 0
        for v in nbrs:
            adj_delta.append(v - prev)
            prev = v
        adj_offsets.append(len(adj_delta))

        p = positions[u]
        pos_flat.extend([round(p[0], 2), round(p[1], 2), round(p[2], 2)])
        col = COMM_PALETTE[node_comm[u] % len(COMM_PALETTE)]
        comm_col_flat.extend(col)

        rec = nodos_by_id[u]
        idx = id_to_idx[u]
        if rec["es_tarjan"] == 1:
            tarjan_ids.append(idx)
        if rec["es_hub"] == 1:
            hub_ids.append(idx)
        if rec["es_aleat"] == 1:
            aleat_ids.append(idx)
        meta.append([int(u), int(rec["grado"]), int(node_comm[u]),
                     int(rec["es_tarjan"]), int(rec["es_hub"]), int(rec["es_aleat"])])

    payload = {
        "metrics": metrics,
        "prop": prop,
        "war": war,
        "barridoK": barrido_k,
        "metaGraph": meta_graph,
        "radial": radial,
        "graph3d": {
            "numNodes": len(nodes),
            "patientZeroIdx": id_to_idx[p0],
            "topHub": id_to_idx[top_hub],
            "tarjanIds": tarjan_ids,
            "hubIds": hub_ids,
            "aleatIds": aleat_ids,
            "pos": pos_flat,
            "commCol": comm_col_flat,
            "meta": meta,
            "baseEdges": base_edges,
            "adjOffsets": adj_offsets,
            "adjDelta": adj_delta,
        },
    }

    print("4/4 Escribiendo results/index.html...")
    json_str = json.dumps(payload, separators=(",", ":")).replace("</", "<\\/")
    html = HTML_TEMPLATE.replace("__DATA_JSON__", json_str)
    out_path = "results/index.html"
    os.makedirs("results", exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(html)
    size_kb = len(html.encode("utf-8")) / 1024
    print(f"Listo: {out_path} ({size_kb:.0f} KB, comunidades via {algo_name}). Abrelo en Chrome o Edge.")


if __name__ == "__main__":
    main()
