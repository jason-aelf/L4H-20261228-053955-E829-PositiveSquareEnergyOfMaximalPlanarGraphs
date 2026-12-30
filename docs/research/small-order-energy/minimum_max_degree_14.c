/* SPDX-License-Identifier: Apache-2.0 */
/* plantri output filter. The generator's search tree is unchanged. */
#define FILTER has_degree_at_least_14

static int
has_degree_at_least_14(int nbtot, int nbop, int doflip)
{
    (void)nbtot;
    (void)nbop;
    (void)doflip;
    for (int vertex = 0; vertex < nv; ++vertex)
        if (degree[vertex] >= 14)
            return TRUE;
    return FALSE;
}
