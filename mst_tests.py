"""
Тестирование алгоритмов Прима и Краскала.

Запуск:
    python mst_tests.py graph     # рис. 3.1 и 3.2: граф и его остов
    python mst_tests.py correct   # проверка совпадения весов остова
    python mst_tests.py repeat    # замеры повторного вызова
    python mst_tests.py size      # измерение времени при разном размере графа
    python mst_tests.py changes   # изменение графа
    python mst_tests.py all       # запуск всех тестов
"""

import ctypes
import statistics
import sys
import time

import numpy as np

from python_wrapper import (mst_lib, GraphEdge, PrimCache, KruskalCache)

START = 0
c_int = ctypes.c_int


# Генерация связного графа

def generate_graph(n, edge_prob=0.05, seed=None, max_weight=100):
    rng = np.random.default_rng(seed)
    tree_second = np.arange(1, n)
    tree_first = (rng.random(n - 1) * tree_second).astype(np.int64)
    keys = [tree_first * n + tree_second]

    pairs_total = n * (n - 1) // 2
    extra = rng.binomial(pairs_total, edge_prob)
    a = rng.integers(0, n, extra)
    b = rng.integers(0, n, extra)
    mask = a != b
    lo = np.minimum(a[mask], b[mask])
    hi = np.maximum(a[mask], b[mask])
    keys.append(lo * n + hi)

    keys = np.unique(np.concatenate(keys))
    first = keys // n
    second = keys % n
    weight = rng.integers(1, max_weight + 1, len(keys))
    edges = np.ascontiguousarray(
        np.stack([first, second, weight], axis=1), dtype=np.int32
    )

    adj = np.zeros(n * n, dtype=np.int32)
    adj[first * n + second] = weight
    adj[second * n + first] = weight
    return edges, adj


def _ptr(arr, ctype):
    return arr.ctypes.data_as(ctypes.POINTER(ctype))


_ROWS = {}


def _rows(n, adj):
    """Формирование указателей на строки матрицы смежности."""

    key = (adj.ctypes.data, n)
    rows = _ROWS.get(key)
    if rows is None:
        base = adj.ctypes.data
        rows = (ctypes.POINTER(c_int) * n)()
        for i in range(n):
            rows[i] = ctypes.cast(
                base + i * n * 4,
                ctypes.POINTER(c_int)
            )
        _ROWS[key] = rows
    return rows


def out_buffers(n):
    """Создание выходных буферов для результатов алгоритмов."""
    return (
        np.zeros(n, dtype=np.int32),
        np.zeros((max(n - 1, 1), 3), dtype=np.int32),
        c_int(0)
    )


def prim_basic(n, adj, parent=None):
    if parent is None:
        parent = np.zeros(n, dtype=np.int32)
    weight = mst_lib.prim_min_spanning_tree(
        n, _rows(n, adj), START, _ptr(parent, c_int)
    )
    return weight, parent


def kruskal_basic(n, edges, mst=None, work=None):
    """Подготовка массива рёбер для алгоритма Краскала."""

    if work is None:
        work = edges.copy()
    if mst is None:
        mst = np.zeros((max(n - 1, 1), 3), dtype=np.int32)
    cnt = c_int(0)
    weight = mst_lib.kruskal_min_spanning_tree(
        n, len(work),
        _ptr(work, GraphEdge),
        _ptr(mst, GraphEdge),
        ctypes.byref(cnt)
    )
    return weight, mst[:cnt.value]


def new_prim_cache():
    return PrimCache()          # Создание пустого кэша Прима


def new_kruskal_cache():
    return KruskalCache()       # Создание пустого кэша Краскала


def prim_memo(n, adj, ver, cache, upd=(-1, -1, -1), parent=None):
    if parent is None:
        parent = np.zeros(n, dtype=np.int32)
    return mst_lib.prim_memoized(
        n, _rows(n, adj), START, ver,
        upd[0], upd[1], upd[2],
        _ptr(parent, c_int),
        ctypes.byref(cache)
    )


def kruskal_memo(n, edges, ver, cache, upd=(-1, -1, -1),
                 mst=None, cnt=None):
    if mst is None:
        mst = np.zeros((max(n - 1, 1), 3), dtype=np.int32)
    if cnt is None:
        cnt = c_int(0)
    return mst_lib.kruskal_memoized(
        n, len(edges),
        _ptr(edges, GraphEdge),
        ver, upd[0], upd[1], upd[2],
        _ptr(mst, GraphEdge),
        ctypes.byref(cnt),
        ctypes.byref(cache)
    )


def timeit(func, repeats=1):
    """Измерение среднего времени выполнения функции."""
    t0 = time.perf_counter()
    for _ in range(repeats):
        func()
    return (time.perf_counter() - t0) / repeats


# Построение графа и минимального остова

def test_graph(n=50):
    import matplotlib.pyplot as plt
    import networkx as nx

    edges, _ = generate_graph(n, edge_prob=0.1, seed=42)
    w_prim, _ = prim_basic(n, _adj_of(n, edges))
    w_kr, mst = kruskal_basic(n, edges)
    print(f"Граф: {n} вершин, {len(edges)} рёбер")
    print(f"Вес остова (Прим):    {w_prim}")
    print(f"Вес остова (Краскал): {w_kr}")

    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_weighted_edges_from([tuple(map(int, e)) for e in edges])
    pos = nx.spring_layout(G, seed=42)
    mst_list = [(int(u), int(v)) for u, v, _ in mst]

    for title, fname, red in (
        ("Исходный граф сети", "graph_original.png", None),
        ("Минимальное остовное дерево сети", "graph_mst.png", mst_list)
    ):
        plt.figure(figsize=(10, 7))
        nx.draw_networkx_edges(
            G, pos, edge_color="lightgray", width=1
        )
        if red:
            nx.draw_networkx_edges(
                G, pos, edgelist=red, edge_color="red", width=2
            )
        nx.draw_networkx_nodes(
            G, pos, node_color="skyblue", node_size=500
        )
        nx.draw_networkx_labels(G, pos)
        plt.axis("off")
        plt.savefig(fname, dpi=150, bbox_inches="tight")
        print("Сохранено:", fname)
        plt.show()


def _adj_of(n, edges):
    adj = np.zeros(n * n, dtype=np.int32)
    adj[edges[:, 0].astype(np.int64) * n + edges[:, 1]] = edges[:, 2]
    adj[edges[:, 1].astype(np.int64) * n + edges[:, 0]] = edges[:, 2]
    return adj


# Проверка совпадения весов остова

def test_correct():
    print("Сравнение весов остова, найденных алгоритмами Прима и Краскала")
    print(
        f"{'Граф':<6}{'Вершин':>8}{'Рёбер':>10}"
        f"{'Прим':>8}{'Краскал':>10}{'Совпадает':>12}"
    )
    ok_all = True
    for seed, n in enumerate([50, 100, 200, 500, 1000], start=1):
        edges, adj = generate_graph(n, 0.05, seed=seed)
        wp, _ = prim_basic(n, adj)
        wk, _ = kruskal_basic(n, edges)
        ok = wp == wk
        ok_all &= ok
        print(
            f"{seed:<6}{n:>8}{len(edges):>10}"
            f"{wp:>8}{wk:>10}{'да' if ok else 'НЕТ':>12}"
        )
    print(
        "Итог теста 1:",
        "все веса совпали" if ok_all else "ЕСТЬ РАСХОЖДЕНИЯ"
    )


# Измерение времени повторного вызова алгоритмов

def test_repeat(sizes=(100, 1000, 10000)):
    for n in sizes:
        print(f"\nГенерация графа на {n} вершин")
        edges, adj = generate_graph(n, 0.05, seed=n)
        print(f"Сгенерировано рёбер: {len(edges)}")
        reps_base = 5 if n <= 1000 else 1
        reps_memo = 2000 if n <= 1000 else 200
        parent, mst, cnt = out_buffers(n)

        # АЛГОРИТМ ПРИМА
        t_base = statistics.median(
            timeit(lambda: prim_basic(n, adj, parent))
            for _ in range(reps_base)
        )
        cache = new_prim_cache()
        w_memo = prim_memo(n, adj, 1, cache, parent=parent)
        t_memo = timeit(
            lambda: prim_memo(n, adj, 1, cache, parent=parent),
            reps_memo
        )
        same = (
            w_memo == prim_basic(n, adj, parent)[0]
            == prim_memo(n, adj, 1, cache, parent=parent)
        )
        print(f"Прим: повторный вызов на неизменном графе (n={n})")
        print(f"   Без кэша:  {t_base:.6f} сек")
        print(f"   С кэшем:   {t_memo:.6f} сек (среднее по {reps_memo} вызовам)")
        print(
            f"   Ускорение: {t_base / t_memo:.1f} раз; "
            f"вес совпал: {'да' if same else 'НЕТ'}"
        )

        # АЛГОРИТМ КРАСКАЛА
        works = [edges.copy() for _ in range(reps_base)]
        t_base = statistics.median(
            timeit(lambda w=w: kruskal_basic(n, edges, mst, w))
            for w in works
        )
        cache = new_kruskal_cache()
        w_memo = kruskal_memo(n, edges, 1, cache, mst=mst, cnt=cnt)
        t_memo = timeit(
            lambda: kruskal_memo(n, edges, 1, cache, mst=mst, cnt=cnt),
            reps_memo
        )
        same = (
            w_memo == kruskal_basic(n, edges, mst)[0]
            == kruskal_memo(n, edges, 1, cache, mst=mst, cnt=cnt)
        )
        print(f"Краскал: повторный вызов на неизменном графе (n={n})")
        print(f"   Без кэша:  {t_base:.6f} сек")
        print(f"   С кэшем:   {t_memo:.6f} сек (среднее по {reps_memo} вызовам)")
        print(
            f"   Ускорение: {t_base / t_memo:.1f} раз; "
            f"вес совпал: {'да' if same else 'НЕТ'}"
        )


# Измерение времени работы алгоритмов при разном числе вершин

def test_size(sizes=(100, 300, 500, 800, 1000), repeats=10):
    import matplotlib.pyplot as plt

    print("Замеры для разного размера графа (среднее по %d вызовам)" % repeats)
    t_prim, t_kr = [], []
    for n in sizes:
        edges, adj = generate_graph(n, 0.05, seed=n)
        parent, mst, _ = out_buffers(n)
        works = [edges.copy() for _ in range(repeats)]
        t_prim.append(timeit(lambda: prim_basic(n, adj, parent), repeats))
        t0 = time.perf_counter()
        for w in works:
            kruskal_basic(n, edges, mst, w)
        t_kr.append((time.perf_counter() - t0) / repeats)
        print(
            f"n={n}: Прим={t_prim[-1]:.5f}с, "
            f"Краскал={t_kr[-1]:.5f}с, рёбер={len(edges)}"
        )

    plt.figure(figsize=(8, 5))
    plt.plot(sizes, t_prim, marker="o", label="Прим (базовый)")
    plt.plot(sizes, t_kr, marker="s", label="Краскал (базовый)")
    plt.xlabel("Количество вершин (n)")
    plt.ylabel("Время (сек)")
    plt.title("Зависимость времени от размера графа")
    plt.legend()
    plt.grid(True)
    plt.savefig("graph_size.png", dpi=150)
    print("Сохранено: graph_size.png")
    plt.show()


# Проверка работы алгоритмов при изменении графа

def test_changes(n=50, steps=15):
    print(
        f"Изменение графа (n = {n}): "
        "мемоизированные версии и базовые алгоритмы"
    )
    rng = np.random.default_rng(2026)
    edges, adj = generate_graph(n, 0.1, seed=2026)
    ver = 1
    pc, kc = new_prim_cache(), new_kruskal_cache()
    prim_memo(n, adj, ver, pc)
    kruskal_memo(n, edges, ver, kc)

    kinds = [
        "добавление ребра",
        "уменьшение веса ребра остова",
        "увеличение веса ребра остова",
        "уменьшение веса ребра вне остова",
        "увеличение веса ребра вне остова"
    ]
    print(
        f"{'Шаг':<4}{'Изменение':<36}{'Версия':>7}"
        f"{'Прим баз.':>11}{'Прим мем.':>11}"
        f"{'Краск. баз.':>13}{'Краск. мем.':>13}{'Верно':>7}"
    )
    good = 0
    for step in range(1, steps + 1):
        kind = kinds[(step - 1) % len(kinds)]
        _, mst = kruskal_basic(n, edges)
        mst_set = {
            (min(int(a), int(b)), max(int(a), int(b)))
            for a, b, _ in mst
        }

        if kind == kinds[0]:
            u, v = sorted(
                int(t) for t in rng.choice(n, 2, replace=False)
            )
            while adj[u * n + v] != 0:
                u, v = sorted(
                    int(t) for t in rng.choice(n, 2, replace=False)
                )
            w = int(rng.integers(1, 101))
            edges = np.vstack([
                edges,
                np.array([[u, v, w]], dtype=np.int32)
            ])
        else:
            in_tree = kind.endswith("остова") and "вне" not in kind
            pool = [
                k for k, (a, b, _) in enumerate(edges)
                if (
                    (min(int(a), int(b)), max(int(a), int(b)))
                    in mst_set
                ) == in_tree
            ]
            k = int(rng.choice(pool))
            u, v, old = (int(t) for t in edges[k])
            delta = int(rng.integers(1, 31))
            w = (
                max(1, old - delta)
                if kind.startswith("уменьшение")
                else min(100, old + delta)
            )
            if w == old:
                w = old + 1 if old < 100 else old - 1
            edges[k, 2] = w

        adj[u * n + v] = adj[v * n + u] = w

        ver += 1
        upd = (u, v, w)
        wpb = prim_basic(n, adj)[0]
        wkb = kruskal_basic(n, edges)[0]
        wpm = prim_memo(n, adj, ver, pc, upd)
        wkm = kruskal_memo(n, edges, ver, kc, upd)
        ok = wpb == wpm == wkb == wkm
        good += ok
        print(
            f"{step:<4}{kind:<36}{ver:>7}"
            f"{wpb:>11}{wpm:>11}{wkb:>13}{wkm:>13}"
            f"{'да' if ok else 'НЕТ':>7}"
        )
    print(f"Итог теста 2: верных результатов {good} из {steps}")


TESTS = {
    "graph": test_graph,
    "correct": test_correct,
    "repeat": test_repeat,
    "size": test_size,
    "changes": test_changes
}


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what == "all":
        for name in ("graph", "correct", "repeat", "size", "changes"):
            TESTS[name]()
            print()
    elif what in TESTS:
        TESTS[what]()
    else:
        print(__doc__)