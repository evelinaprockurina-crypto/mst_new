#include <stdlib.h>
#include <string.h>
#include <limits.h>

// Структура, описывающая одно ребро графа
typedef struct {
    int vert_first;
    int vert_second;
    int edge_weight;
} graph_edge;

// Структура кэша для алгоритма Прима
typedef struct {
    int graph_ver;      // Версия графа
    int vert_cnt;       // Количество вершин
    int start_vert;     // Стартовая вершина
    int total_weight;   // Суммарный вес остова
    int *parent_vert;   // Массив родительских вершин (сам остов)
    int *min_weight;    // Массив минимальных весов для присоединения
} prim_cache;

// Структура кэша для алгоритма Краскала
typedef struct {
    int graph_ver;          // Версия графа
    int vert_cnt;           // Количество вершин
    int edge_cnt;           // Количество рёбер
    int mst_edge_cnt;       // Количество рёбер в остове
    int total_weight;       // Суммарный вес остова
    graph_edge *sorted_edges; // Отсортированный список рёбер
    graph_edge *mst_edges;    // Массив рёбер остова
    int *comp_parent;       // Массив родителей
    int *comp_rank;         // Массив рангов
} kruskal_cache;

// БАЗОВЫЙ АЛГОРИТМ ПРИМА
int prim_min_spanning_tree(int vert_cnt, int **adj_mat,
                           int start_vert, int *parent_vert) {
    int *min_weight = (int *)malloc((size_t)vert_cnt * sizeof(int));
    int *is_in_mst = (int *)malloc((size_t)vert_cnt * sizeof(int));
    int total_weight = 0;

    if (min_weight != NULL && is_in_mst != NULL) {
        // Инициализация массивов: все вершины вне дерева, веса бесконечны
        for (int idx_vert = 0; idx_vert < vert_cnt; idx_vert++) {
            min_weight[idx_vert]  = INT_MAX;
            parent_vert[idx_vert] = -1;
            is_in_mst[idx_vert]   = 0;
        }
        min_weight[start_vert] = 0;

        // Основной цикл: добавляем по одной вершине в остов
        for (int idx_step = 0; idx_step < vert_cnt; idx_step++) {
            int min_key = INT_MAX;
            int curr_vert = -1;

            // Ищем непосещённую вершину с минимальным весом ребра
            for (int idx_vert = 0; idx_vert < vert_cnt; idx_vert++) {
                if (is_in_mst[idx_vert] == 0 &&
                    min_weight[idx_vert] < min_key) {
                    min_key = min_weight[idx_vert];
                    curr_vert = idx_vert;
                }
            }

            if (curr_vert != -1) {
                is_in_mst[curr_vert] = 1;
                total_weight += min_weight[curr_vert];

                // Обновляем веса для соседей добавленной вершины
                for (int idx_nbr = 0; idx_nbr < vert_cnt; idx_nbr++) {
                    int edge_weight = adj_mat[curr_vert][idx_nbr];
                    if (edge_weight > 0 &&
                        is_in_mst[idx_nbr] == 0 &&
                        edge_weight < min_weight[idx_nbr]) {
                        min_weight[idx_nbr] = edge_weight;
                        parent_vert[idx_nbr] = curr_vert;
                    }
                }
            }
        }
    } else {
        total_weight = -1; // Ошибка выделения памяти
    }

    free(min_weight);
    free(is_in_mst);
    return total_weight;
}

// Модифицированный базовый Прим
int prim_min_spanning_tree_cached(int vert_cnt, int **adj_mat,
                                  int start_vert, int *parent_vert,
                                  int *min_weight) {
    int *is_in_mst = (int *)malloc((size_t)vert_cnt * sizeof(int));
    int total_weight = 0;

    if (is_in_mst != NULL) {
        for (int idx_vert = 0; idx_vert < vert_cnt; idx_vert++) {
            min_weight[idx_vert]  = INT_MAX;
            parent_vert[idx_vert] = -1;
            is_in_mst[idx_vert]   = 0;
        }
        min_weight[start_vert] = 0;

        for (int idx_step = 0; idx_step < vert_cnt; idx_step++) {
            int min_key = INT_MAX;
            int curr_vert = -1;

            for (int idx_vert = 0; idx_vert < vert_cnt; idx_vert++) {
                if (is_in_mst[idx_vert] == 0 &&
                    min_weight[idx_vert] < min_key) {
                    min_key = min_weight[idx_vert];
                    curr_vert = idx_vert;
                }
            }

            if (curr_vert != -1) {
                is_in_mst[curr_vert] = 1;
                total_weight += min_weight[curr_vert];

                for (int idx_nbr = 0; idx_nbr < vert_cnt; idx_nbr++) {
                    int edge_weight = adj_mat[curr_vert][idx_nbr];
                    if (edge_weight > 0 &&
                        is_in_mst[idx_nbr] == 0 &&
                        edge_weight < min_weight[idx_nbr]) {
                        min_weight[idx_nbr] = edge_weight;
                        parent_vert[idx_nbr] = curr_vert;
                    }
                }
            }
        }
    } else {
        total_weight = -1;
    }

    free(is_in_mst);
    return total_weight;
}

// Функция локального обновления остова Прима при изменении одного ребра
int prim_try_local_update(int vert_cnt, int upd_first, int upd_second,
                          int upd_weight, prim_cache *cache) {
    int is_updated = 0;

    // Проверяем, является ли изменённое ребро ребром дерева
    int is_tree_edge = (cache->parent_vert[upd_first] == upd_second ||
                        cache->parent_vert[upd_second] == upd_first);

    if (is_tree_edge == 1) {
        // Ребро уже в остове: обновляем его вес и суммарный вес
        int child_vert = (cache->parent_vert[upd_first] == upd_second) 
                 ? upd_first 
                 : upd_second;
        int old_weight = cache->min_weight[child_vert];

        if (upd_weight > 0 && upd_weight <= old_weight) {
            cache->total_weight += (upd_weight - old_weight);
            cache->min_weight[child_vert] = upd_weight;
            is_updated = 1;
        }
    } else if (upd_weight > 0) {
        // Новое ребро: ищем путь между его концами в текущем остове
        int *is_visited = (int *)calloc((size_t)vert_cnt, sizeof(int));

        if (is_visited != NULL) {
            int trace_vert = upd_first;

            // Помечаем всех предков первой вершины
            while (trace_vert != -1) {
                is_visited[trace_vert] = 1;
                trace_vert = cache->parent_vert[trace_vert];
            }

            // Ищем ближайшего общего предка
            int common_anc = upd_second;
            while (common_anc != -1 && is_visited[common_anc] == 0) {
                common_anc = cache->parent_vert[common_anc];
            }

            if (common_anc != -1) {
                int max_weight = -1;
                int max_child  = -1;
                int on_first   = 1;

                // Ищем самое тяжёлое ребро на пути от первой вершины
                trace_vert = upd_first;
                while (trace_vert != common_anc) {
                    if (cache->min_weight[trace_vert] > max_weight) {
                        max_weight = cache->min_weight[trace_vert];
                        max_child = trace_vert;
                        on_first = 1;
                    }
                    trace_vert = cache->parent_vert[trace_vert];
                }

                // Ищем самое тяжёлое ребро на пути от второй вершины
                trace_vert = upd_second;
                while (trace_vert != common_anc) {
                    if (cache->min_weight[trace_vert] > max_weight) {
                        max_weight = cache->min_weight[trace_vert];
                        max_child = trace_vert;
                        on_first = 0;
                    }
                    trace_vert = cache->parent_vert[trace_vert];
                }

                // Если новое ребро легче тяжёлого на цикле — заменяем
                if (max_child != -1 && upd_weight < max_weight) {
                    int prev_vert = (on_first == 1) 
                            ? upd_second
                            : upd_first;
                    int prev_weight = upd_weight;
                    int curr_node = (on_first == 1)
                            ? upd_first
                            : upd_second;
                    int stop_node = cache->parent_vert[max_child];

                    // Перестраиваем пути (переставляем родителей)
                    while (curr_node != stop_node) {
                        int next_node = cache->parent_vert[curr_node];
                        int next_weight = cache->min_weight[curr_node];

                        cache->parent_vert[curr_node] = prev_vert;
                        cache->min_weight[curr_node] = prev_weight;
                        prev_vert = curr_node;
                        prev_weight = next_weight;
                        curr_node = next_node;
                    }
                    cache->total_weight += (upd_weight - max_weight);
                }
                is_updated = 1;
            }
            free(is_visited);
        }
    }
    return is_updated;
}

// ОБЕРТКА ПРИМА С МЕМОИЗАЦИЕЙ
int prim_memoized(int vert_cnt, int **adj_mat, int start_vert,
                  int curr_ver, int upd_first, int upd_second,
                  int upd_weight, int *parent_vert, prim_cache *cache) {
    int total_weight = 0;
    int need_rebuild = 1;

    // 1. Проверка кэша
    if (cache->parent_vert != NULL && cache->min_weight != NULL &&
        cache->vert_cnt == vert_cnt && cache->start_vert == start_vert) {
        if (cache->graph_ver == curr_ver) {
            // Полное совпадение версии: копируем результат
            memcpy(parent_vert, cache->parent_vert, 
                  (size_t)vert_cnt * sizeof(int));
            total_weight = cache->total_weight;
            need_rebuild = 0;
        } else if (cache->graph_ver == curr_ver - 1 &&
                   upd_first != -1 && upd_second != -1) {
            // Версия отличается на 1: пробуем локальное обновление
            if (prim_try_local_update(vert_cnt, upd_first, upd_second,
                                      upd_weight, cache) == 1) {
                cache->graph_ver = curr_ver;
                memcpy(parent_vert, cache->parent_vert,     
                      (size_t)vert_cnt * sizeof(int));
                total_weight = cache->total_weight;
                need_rebuild = 0;
            }
        }
    }

    // 2. Полный пересчёт (если кэш не подошёл)
    if (need_rebuild == 1) {
        int *min_weight = (int *)malloc((size_t)vert_cnt * sizeof(int));

        if (min_weight != NULL) {
            total_weight = prim_min_spanning_tree_cached(
                vert_cnt, adj_mat, 
                start_vert, parent_vert, 
                min_weight);

            if (total_weight != -1) {
                // Выделяем память под кэш, если её ещё нет
                if (cache->vert_cnt != vert_cnt ||
                    cache->parent_vert == NULL || 
                    cache->min_weight == NULL) {
                    free(cache->parent_vert);
                    free(cache->min_weight);
                    cache->parent_vert = (int*)malloc
                    ((size_t)vert_cnt * sizeof(int));
                    cache->min_weight = (int *)malloc
                    ((size_t)vert_cnt * sizeof(int));
                }

                // Сохраняем результат в кэш
                if (cache->parent_vert != NULL && 
                    cache->min_weight != NULL) {
                    memcpy(cache->parent_vert, 
                           parent_vert, 
                           (size_t)vert_cnt * sizeof(int));
                    memcpy(cache->min_weight, 
                            min_weight, 
                            (size_t)vert_cnt * sizeof(int));
                    cache->graph_ver = curr_ver;
                    cache->vert_cnt = vert_cnt;
                    cache->start_vert = start_vert;
                    cache->total_weight = total_weight;
                } else {
                    cache->graph_ver = -1; // Ошибка выделения памяти
                }
            }
        } else {
            total_weight = -1;
        }
        free(min_weight);
    }
    return total_weight;
}

// Компаратор для сортировки рёбер по весу
int compare_edges(const void *left_ptr, const void *right_ptr) {
    const graph_edge *left_edge = (const graph_edge *)left_ptr;
    const graph_edge *right_edge = (const graph_edge *)right_ptr;
    int cmp_res = 0;

    if (left_edge->edge_weight < right_edge->edge_weight) {
        cmp_res = -1;
    } else if (left_edge->edge_weight > right_edge->edge_weight) {
        cmp_res = 1;
    }
    return cmp_res;
}

// Сортировка массива рёбер по весу
int sort_edges(int edge_cnt, graph_edge *edges) {
    if (edge_cnt > 1) {
        qsort(edges, (size_t)edge_cnt, 
              sizeof(graph_edge), compare_edges);
    }
    return 0;
}

// Поиск корня компоненты связности для вершины
int find_set(int *parent_vert, int target_vert) {
    int root_vert = target_vert;
    int curr_vert = target_vert;

    // Ищем корень
    while (parent_vert[root_vert] != root_vert) {
        root_vert = parent_vert[root_vert];
    }
    
    // Сжимаем пути (перенаправляем всех напрямую к корню)
    while (curr_vert != root_vert) {
        int next_vert = parent_vert[curr_vert];
        parent_vert[curr_vert] = root_vert;
        curr_vert = next_vert;
    }
    return root_vert;
}

// Объединение двух компонент связности по рангу
int union_sets(int *parent_vert, int *set_rank, 
               int vert_first, int vert_second) {
    int root_first = find_set(parent_vert, vert_first);
    int root_second = find_set(parent_vert, vert_second);
    int is_merged = 0;

    if (root_first != root_second) {
        if (set_rank[root_first] < set_rank[root_second]) {
            parent_vert[root_first] = root_second;
        } else if (set_rank[root_first] > set_rank[root_second]) {
            parent_vert[root_second] = root_first;
        } else {
            parent_vert[root_second] = root_first;
            set_rank[root_first]++;
        }
        is_merged = 1;
    }
    return is_merged;
}

// БАЗОВЫЙ АЛГОРИТМ КРАСКАЛА
int kruskal_min_spanning_tree(int vert_cnt, int edge_cnt, 
                              graph_edge *edges, 
                              graph_edge *mst_edges, 
                              int *out_mst_cnt) {
    int *parent_vert = (int *)malloc((size_t)vert_cnt * sizeof(int));
    int *set_rank = (int *)malloc((size_t)vert_cnt * sizeof(int));
    int total_weight = 0;
    int mst_edge_cnt = 0;

    if (parent_vert != NULL && set_rank != NULL) {
        sort_edges(edge_cnt, edges); // Сортируем рёбра по весу

        // Инициализация: каждая вершина — своя компонента
        for (int idx_vert = 0; idx_vert < vert_cnt; idx_vert++) {
            parent_vert[idx_vert] = idx_vert;
            set_rank[idx_vert] = 0;
        }

        // Проходим по отсортированным рёбрам
        for (int idx_edge = 0; idx_edge < edge_cnt &&
             mst_edge_cnt < vert_cnt - 1; idx_edge++) {
            int vert_first = edges[idx_edge].vert_first;
            int vert_second = edges[idx_edge].vert_second;

            // Если вершины в разных компонентах — добавляем ребро в остов
            if (find_set(parent_vert, 
                vert_first) != 
                find_set(parent_vert, 
                vert_second)) {
                union_sets(parent_vert, set_rank, 
                           vert_first, vert_second);
                mst_edges[mst_edge_cnt] = edges[idx_edge];
                total_weight += edges[idx_edge].edge_weight;
                mst_edge_cnt++;
            }
        }
    } else {
        total_weight = -1;
    }

    if (out_mst_cnt != NULL) {
        *out_mst_cnt = mst_edge_cnt;
    }
    free(parent_vert);
    free(set_rank);
    return total_weight;
}

// АЛГОРИТМ КРАСКАЛА С МЕМОИЗАЦИЕЙ
int kruskal_memoized(int vert_cnt, int edge_cnt, graph_edge *edges,
                     int curr_ver, int upd_first, int upd_second, 
                     int upd_weight, graph_edge *mst_edges, 
                     int *out_mst_cnt, kruskal_cache *cache) {
    int total_weight = 0;
    int mst_edge_cnt = 0;
    int need_dsu     = 1;
    int has_sorted   = 0;

    // 1. Проверка кэша
    if (cache->sorted_edges != NULL && cache->mst_edges != NULL &&
        cache->comp_parent != NULL && cache->comp_rank != NULL &&
        cache->vert_cnt == vert_cnt) {
        
        // Полное совпадение версии: копируем готовый остов
        if (cache->graph_ver == curr_ver && 
            cache->edge_cnt == edge_cnt) {
            memcpy(mst_edges, cache->mst_edges, 
                  (size_t)cache->mst_edge_cnt * sizeof(graph_edge));
            total_weight = cache->total_weight;
            mst_edge_cnt = cache->mst_edge_cnt;
            need_dsu = 0;
        } 
        // Версия отличается на 1: пробуем локально обновить список рёбер
        else if (cache->graph_ver == curr_ver - 1 && 
                 upd_first != -1 && 
                 upd_second != -1) {
            if (cache->edge_cnt == edge_cnt) {
                // Изменение веса существующего ребра
                int found_idx = -1;
                for (int idx_edge = 0; 
                     idx_edge < edge_cnt; 
                     idx_edge++) {
                    int same_dir = (cache->
                                    sorted_edges[idx_edge].vert_first ==
                                    upd_first &&
                                    cache->
                                    sorted_edges[idx_edge].vert_second ==
                                    upd_second);
                    int rev_dir = (cache->
                                   sorted_edges[idx_edge].vert_first ==
                                   upd_second &&
                                   cache->
                                   sorted_edges[idx_edge].vert_second ==
                                   upd_first);
                    if (found_idx == -1 && 
                       (same_dir == 1 || rev_dir == 1)) {
                        found_idx = idx_edge;
                    }
                }
                
                if (found_idx != -1) {
                    graph_edge upd_edge = cache->sorted_edges[found_idx];
                    int old_weight = upd_edge.edge_weight;
                    int in_mst = 0;
                    upd_edge.edge_weight = upd_weight;

                    // Сдвигаем ребро влево (если вес уменьшился)
                    while (found_idx > 0 &&
                           cache->
                           sorted_edges[found_idx - 1].edge_weight >
                           upd_edge.edge_weight) {
                        cache->
                        sorted_edges[found_idx] = 
                        cache->sorted_edges[found_idx - 1];
                        found_idx--;
                    }
                    // Сдвигаем ребро вправо (если вес увеличился)
                    while (found_idx < edge_cnt - 1 &&
                           cache->
                           sorted_edges[found_idx + 1].edge_weight <
                           upd_edge.edge_weight) {
                        cache->sorted_edges[found_idx] = cache->
                        sorted_edges[found_idx + 1];
                        found_idx++;
                    }
                    cache->sorted_edges[found_idx] = upd_edge;
                    has_sorted = 1;

                    // Проверка, входит ли изменённое ребро в текущий остов
                    for (int idx_mst = 0; 
                         idx_mst < cache->mst_edge_cnt; 
                         idx_mst++) {
                        int same_dir = (cache->
                                        mst_edges[idx_mst].vert_first ==
                                        upd_first &&
                                        cache->
                                        mst_edges[idx_mst].vert_second ==
                                        upd_second);
                        int rev_dir = (cache->
                                       mst_edges[idx_mst].vert_first ==
                                       upd_second &&
                                       cache->
                                       mst_edges[idx_mst].vert_second ==
                                       upd_first);
                        if (same_dir == 1 || rev_dir == 1) {
                            in_mst = 1;
                        }
                    }
                    
                    // Если ребро не в остове и его вес не уменьшился — 
                    //остов не меняется
                    if (in_mst == 0 && upd_weight >= old_weight) {
                        memcpy(mst_edges, cache->mst_edges,
                               (size_t)cache->
                                mst_edge_cnt * sizeof(graph_edge));
                        total_weight = cache->total_weight;
                        mst_edge_cnt = cache->mst_edge_cnt;
                        cache->graph_ver = curr_ver;
                        need_dsu = 0;
                    }
                }
            } 
            // Добавление нового ребра в отсортированный список
            else if (cache->edge_cnt == edge_cnt - 1 && 
                     upd_weight > 0) {
                graph_edge *grown_edges = (graph_edge *)realloc(
                    cache->sorted_edges, 
                    (size_t)edge_cnt * sizeof(graph_edge));
                if (grown_edges != NULL) {
                    int ins_idx = edge_cnt - 1;
                    graph_edge new_edge;
                    new_edge.vert_first = upd_first;
                    new_edge.vert_second = upd_second;
                    new_edge.edge_weight = upd_weight;

                    // Вставка со сдвигом
                    while (ins_idx > 0 &&
                           grown_edges[ins_idx - 1].edge_weight > 
                           new_edge.edge_weight) {
                        grown_edges[ins_idx] = 
                        grown_edges[ins_idx - 1];
                        ins_idx--;
                    }
                    grown_edges[ins_idx] = new_edge;
                    cache->sorted_edges = grown_edges;
                    cache->edge_cnt = edge_cnt;
                    has_sorted = 1;
                } else {
                    cache->graph_ver = -1;
                }
            }
        }
    }

    // 2. Полный пересчёт
    if (need_dsu == 1) {
        if (has_sorted == 0) {
            if (cache->edge_cnt != edge_cnt || 
                cache->sorted_edges == NULL) {
                free(cache->sorted_edges);
                cache->sorted_edges = (graph_edge *)malloc((size_t)
                                       edge_cnt * sizeof(graph_edge));
            }
            if (cache->sorted_edges != NULL) {
                memcpy(cache->sorted_edges, edges, 
                      (size_t)edge_cnt * sizeof(graph_edge));
                sort_edges(edge_cnt, cache->sorted_edges);
                has_sorted = 1;
            }
        }

        if (cache->vert_cnt != vert_cnt || cache->mst_edges == NULL ||
            cache->comp_parent == NULL || cache->comp_rank == NULL) {
            free(cache->mst_edges);
            free(cache->comp_parent);
            free(cache->comp_rank);
            cache->mst_edges = (graph_edge *)malloc((size_t)
                               (vert_cnt - 1) * sizeof(graph_edge));
            cache->comp_parent = (int *)malloc((size_t)
                                  vert_cnt * sizeof(int));
            cache->comp_rank = (int *)malloc((size_t)
                                vert_cnt * sizeof(int));
        }

        if (has_sorted == 1 && cache->mst_edges != NULL &&
            cache->comp_parent != NULL && cache->comp_rank != NULL) {
            for (int idx_vert = 0; idx_vert < vert_cnt; idx_vert++) {
                cache->comp_parent[idx_vert] = idx_vert;
                cache->comp_rank[idx_vert] = 0;
            }
            for (int idx_edge = 0; idx_edge < edge_cnt &&
                 mst_edge_cnt < vert_cnt - 1; idx_edge++) {
                int vert_first = cache->sorted_edges[idx_edge].vert_first;
                int vert_second = cache->
                                  sorted_edges[idx_edge].vert_second;

                if (union_sets(cache->comp_parent, cache->comp_rank,
                               vert_first, vert_second) == 1) {
                    mst_edges[mst_edge_cnt] = cache->
                                              sorted_edges[idx_edge];
                    total_weight += cache->
                                    sorted_edges[idx_edge].edge_weight;
                    mst_edge_cnt++;
                }
            }
            memcpy(cache->mst_edges, mst_edges, 
                  (size_t)mst_edge_cnt * sizeof(graph_edge));
            cache->graph_ver = curr_ver;
            cache->vert_cnt = vert_cnt;
            cache->edge_cnt = edge_cnt;
            cache->mst_edge_cnt = mst_edge_cnt;
            cache->total_weight = total_weight;
        } else {
            cache->graph_ver = -1;
            total_weight = -1;
        }
    }

    if (out_mst_cnt != NULL) {
        *out_mst_cnt = mst_edge_cnt;
    }
    return total_weight;
}