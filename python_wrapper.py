"""Подключение библиотеки на языке C."""
import ctypes
import os
import sys
 
# Имена библиотек для разных операционных систем
_LIB_NAMES = {"win32": "mst_lib_new.dll", "darwin": "libmst.dylib"}
lib_path = os.path.abspath(os.environ.get("MST_LIB", _LIB_NAMES.get(sys.platform, "libmst.so")))
mst_lib = ctypes.CDLL(lib_path)
 
c_int = ctypes.c_int
P = ctypes.POINTER
 
 
class GraphEdge(ctypes.Structure):
    _fields_ = [("vert_first", c_int), ("vert_second", c_int), ("edge_weight", c_int)]
 
 
class PrimCache(ctypes.Structure):
    _fields_ = [("graph_ver", c_int), ("vert_cnt", c_int), ("start_vert", c_int),
                ("total_weight", c_int), ("parent_vert", P(c_int)), ("min_weight", P(c_int))]
 
 
# Структура кэша алгоритма Краскала
class KruskalCache(ctypes.Structure):
    _fields_ = [("graph_ver", c_int), ("vert_cnt", c_int), ("edge_cnt", c_int),
                ("mst_edge_cnt", c_int), ("total_weight", c_int),
                ("sorted_edges", P(GraphEdge)), ("mst_edges", P(GraphEdge)),
                ("comp_parent", P(c_int)), ("comp_rank", P(c_int))]

# Объявление типов аргументов и результатов функций библиотеки
mst_lib.prim_min_spanning_tree.argtypes = [c_int, P(P(c_int)), c_int, P(c_int)]
mst_lib.prim_min_spanning_tree.restype = c_int
mst_lib.prim_memoized.argtypes = [c_int, P(P(c_int)), c_int, c_int, c_int, c_int, c_int,
                                  P(c_int), P(PrimCache)]
mst_lib.prim_memoized.restype = c_int
mst_lib.kruskal_min_spanning_tree.argtypes = [c_int, c_int, P(GraphEdge), P(GraphEdge), P(c_int)]
mst_lib.kruskal_min_spanning_tree.restype = c_int
mst_lib.kruskal_memoized.argtypes = [c_int, c_int, P(GraphEdge), c_int, c_int, c_int, c_int,
                                     P(GraphEdge), P(c_int), P(KruskalCache)]
mst_lib.kruskal_memoized.restype = c_int