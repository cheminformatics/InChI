#!/bin/sh
# Instrumented copy of the Standard InChI reference that dumps the state around C's normalisation
# (mark_alt_bonds_and_taut_groups, tautomeric pass) for each component. Run build_std_oracle.sh first.
# usage: build_norm_dump.sh  -> <repo>/build-std/bin/inchi-1-dump ; run with NORM_DUMP=1, the dump goes to stderr.
#
# Format:
#   IN  <natoms>                       atoms as handed to the normaliser (terminal H removed)
#   A <i> <orig> <el> q=<charge> r=<radical> h=<num_H> iso=<1H,D,T> ep=<t-group> <neighbour>:<bond type> ...
#   OUT <natoms> removed_protons=<n> removed_iso=<a,b,c> flags=<hex>     followed by A lines
#   T <group> mobile=<n> neg=<n>       (members: the atoms with ep=<group>)
# <i> and neighbours are 0-based positions in the component, <orig> is the 1-based input atom number.
set -e
root=$(cd "$(dirname "$0")/../.." && pwd)
d=$root/build-std
s=$d/source/INCHI-1-SRC
[ -d "$s" ] || { echo "run build_std_oracle.sh first" >&2; exit 1; }
w=$d/dump-src
rm -rf "$w"; cp -r "$s" "$w"
python3 - "$w/INCHI_BASE/src/ichimake.c" <<'PY'
import sys
p = sys.argv[1]; src = open(p, encoding='latin-1').read()
helper = r'''
static void dump_atoms_state(const inp_ATOM *at, int n)
{
    int i, k;
    for (i = 0; i < n; i++)
    {
        fprintf(stderr, "A %d %d %s q=%d r=%d h=%d iso=%d,%d,%d ep=%d", i, (int)at[i].orig_at_number, at[i].elname,
            at[i].charge, at[i].radical, at[i].num_H, at[i].num_iso_H[0], at[i].num_iso_H[1], at[i].num_iso_H[2], (int)at[i].endpoint);
        for (k = 0; k < at[i].valence; k++)
            fprintf(stderr, " %d:%d", (int)at[i].neighbor[k], (int)at[i].bond_type[k]);
        fprintf(stderr, "\n");
    }
}
'''
call = '''        ret = mark_alt_bonds_and_taut_groups(ic, pCG,
            out_norm_data[TAUT_YES]->at,'''
assert src.count(call) == 1
src = src.replace(call, '''        if (getenv("NORM_DUMP"))
        {
            fprintf(stderr, "IN %d\\n", num_atoms);
            dump_atoms_state(out_norm_data[TAUT_YES]->at, num_atoms);
        }
''' + call)
after = '        num_removed_H_taut = t_group_info->tni.nNumRemovedExplicitH;\n'
assert src.count(after) == 1
src = src.replace(after, after + r'''        if (getenv("NORM_DUMP"))
        {
            int g;
            fprintf(stderr, "OUT %d removed_protons=%d removed_iso=%d,%d,%d flags=%lx\n", num_atoms,
                (int)t_group_info->tni.nNumRemovedProtons, (int)t_group_info->tni.nNumRemovedProtonsIsotopic[0],
                (int)t_group_info->tni.nNumRemovedProtonsIsotopic[1], (int)t_group_info->tni.nNumRemovedProtonsIsotopic[2],
                (unsigned long)t_group_info->tni.bNormalizationFlags);
            dump_atoms_state(out_norm_data[TAUT_YES]->at, num_atoms);
            for (g = 0; g < t_group_info->num_t_groups; g++)
            {
                const T_GROUP *t = t_group_info->t_group + g;
                fprintf(stderr, "T %d mobile=%d neg=%d", (int)t->nGroupNumber, (int)t->num[0], (int)t->num[1]);
                fprintf(stderr, "\n");
            }
        }
''')
i = src.index('\nint  Create_INChI')
src = src[:i] + helper + src[i:]
if '#include <stdlib.h>' not in src:
    src = '#include <stdio.h>\n#include <stdlib.h>\n' + src
open(p, 'w', encoding='latin-1').write(src)
PY
gcc -O3 -DNDEBUG -fno-strict-aliasing -w -DADD_AMI_MODE -DCOMPILE_ANSI_ONLY -DTARGET_EXE_STANDALONE \
    -I"$w/INCHI_BASE/src" -I"$w/INCHI_EXE/inchi-1/src" \
    "$w"/INCHI_BASE/src/*.c "$w"/INCHI_EXE/inchi-1/src/*.c -lm -o "$d/bin/inchi-1-dump"
echo "built $d/bin/inchi-1-dump"
