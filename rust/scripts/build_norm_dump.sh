#!/bin/sh
# Instrumented copy of the Standard InChI reference that dumps the state around C's normalisation
# (mark_alt_bonds_and_taut_groups, tautomeric pass) for each component. Run build_std_oracle.sh first.
# usage: build_norm_dump.sh  -> <repo>/build-std/bin/inchi-1-dump ; run with NORM_DUMP=1, the dump goes to stderr.
#
# Format:
#   IN  <natoms>                       atoms as handed to the normaliser (terminal H removed)
#   A <i> <orig> <el> q=<charge> r=<radical> h=<num_H> iso=<1H,D,T> ep=<t-group> z=<element> cbv=<chem_bonds_valence>
#       atw=<iso_atw_diff> fl=<cFlags> att=<at_type> cp=<c_point> ring=<cut,ringsys,n,block> <neighbour>:<bond type>:<bond stereo> ...
#   CHANGED <natoms> <inp_ATOM fields that the call modified>
#   OUT <natoms> removed_protons=<n> removed_iso=<a,b,c> flags=<hex>     followed by A lines
#   T <group> mobile=<n> neg=<n>       (members: the atoms with ep=<group>)
#   CANON <taut pass 0|1> atoms=<n> groups=<n>   then the result of C's canonical numbering, in canonical order:
#   ORD <n> <orig numbers>, SYM <n> <symmetry ranks>, CT <len> <connection table>, TCT <len> <mobile-group table>
#   GEOM <pass> atoms=<n> removed=<h>, then per atom X <i> x y z p=<geometric parity> <stereo bond neighbour>:<parity>:<z_prod>:<position>...,
#   RMV centre <canonical number> | RMV bond <hi> <lo>: an element C drops as not stereogenic by symmetry (before STEREO)
#   BPAR before|set|marked <canonical i>><canonical far atom>:<stereo_bond_parity> ...: the bond-end parities around SetKnownStereoBondParities
#   RANKS <nRank:nCanonRank per atom in component order>: the ranks the known pass is called with (before PAR before)
#   CRANK <nSymmRank:nCanonRank per atom>, CPAR <canon>:<stereo_atom_parity>:<parity>, CBPAR <i>><far>:<stereo_bond_parity>:<ord>, CNL <canon>=<neighbours in the sorted list nl>:
#       the state the calculated pass starts from (RemoveCalculatedNonStereo)
#   TRY centre <canonical i> <canonical neighbours j k> ring=<0|1> mode ret1 ret2 inv len | TRY bond <i> <opposite> <neighbour 0> <neighbour 1> ring ret1 ret2 inv len:
#       every attempt of the calculated pass (CreateCheckSymmPaths = ret1, CalculatedPathsParitiesAreIdentical = ret2)
#   PAR before|set|marked <canonical number>:<stereo_atom_parity>:<parity> ...: C's centre parities around SetKnownStereoCenterParities
#   CALC centre <canonical number> ret2=<bits> parity=<stereo_atom_parity>: the calculated pass found the paths of two equivalent neighbours identical
#   per removed explicit H: RH <neighbour> <bond stereo> <isotope> x y z; STEREO/SC/SCI/SB: the final stereo tables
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
        fprintf(stderr, " z=%d cbv=%d atw=%d fl=%d att=%d cp=%d ring=%d,%d,%d,%d", at[i].el_number, at[i].chem_bonds_valence,
            at[i].iso_atw_diff, at[i].cFlags, (int)at[i].at_type, (int)at[i].c_point, at[i].bCutVertex,
            (int)at[i].nRingSystem, (int)at[i].nNumAtInRingSystem, (int)at[i].nBlockSystem);
        for (k = 0; k < at[i].valence; k++)
            fprintf(stderr, " %d:%d:%d", (int)at[i].neighbor[k], (int)at[i].bond_type[k], at[i].bond_stereo[k]);
        fprintf(stderr, "\n");
    }
}
static void dump_geometry(int pass, const inp_ATOM *o, const sp_ATOM *sp, int num_atoms, int nrh)
{
    int k, m;
    fprintf(stderr, "GEOM %d atoms=%d removed=%d\n", pass, num_atoms, nrh);
    for (k = 0; k < num_atoms; k++)
    {
        fprintf(stderr, "X %d %.17g %.17g %.17g p=%d", k, o[k].x, o[k].y, o[k].z, (int)sp[k].parity);
        for (m = 0; m < MAX_NUM_STEREO_BONDS && sp[k].stereo_bond_neighbor[m]; m++)
            fprintf(stderr, " %d:%d:%d:%d", (int)sp[k].stereo_bond_neighbor[m] - 1, (int)sp[k].stereo_bond_parity[m],
                (int)sp[k].stereo_bond_z_prod[m], (int)sp[k].stereo_bond_ord[m]);
        fprintf(stderr, "\n");
        fprintf(stderr, "Y %d p2=%d", k, (int)sp[k].parity2);
        for (m = 0; m < MAX_NUM_STEREO_BONDS && sp[k].stereo_bond_neighbor2[m]; m++)
            fprintf(stderr, " %d:%d:%d:%d", (int)sp[k].stereo_bond_neighbor2[m] - 1, (int)sp[k].stereo_bond_parity2[m],
                (int)sp[k].stereo_bond_z_prod2[m], (int)sp[k].stereo_bond_ord2[m]);
        fprintf(stderr, "\n");
    }
    for (k = num_atoms; k < num_atoms + nrh; k++)
        fprintf(stderr, "RH %d %d %d %.17g %.17g %.17g\n", (int)o[k].neighbor[0], (int)o[k].bond_stereo[0],
            (int)o[k].iso_atw_diff, o[k].x, o[k].y, o[k].z);
}
static void dump_changed_fields(const inp_ATOM *a, const inp_ATOM *b, int n)
{
    int i;
#define F(x) for (i = 0; i < n; i++) if (memcmp(&a[i].x, &b[i].x, sizeof(a[i].x))) { fprintf(stderr, " " #x); break; }
    fprintf(stderr, "CHANGED %d", n);
    F(elname) F(el_number) F(neighbor) F(orig_at_number) F(orig_compt_at_numb) F(bond_stereo) F(bond_type) F(valence)
    F(chem_bonds_valence) F(num_H) F(num_iso_H) F(iso_atw_diff) F(charge) F(radical) F(bAmbiguousStereo) F(cFlags)
    F(at_type) F(component) F(endpoint) F(c_point) F(x) F(y) F(z) F(bUsed0DParity) F(p_parity) F(p_orig_at_num)
    F(sb_ord) F(sn_ord) F(sb_parity) F(sn_orig_at_num) F(bCutVertex) F(nRingSystem) F(nNumAtInRingSystem) F(nBlockSystem)
#undef F
    fprintf(stderr, "\n");
}
'''
call = '''        ret = mark_alt_bonds_and_taut_groups(ic, pCG,
            out_norm_data[TAUT_YES]->at,'''
assert src.count(call) == 1
src = src.replace(call, '''        static inp_ATOM dump_before[32768];
        if (getenv("NORM_DUMP"))
        {
            fprintf(stderr, "IN %d\\n", num_atoms);
            dump_atoms_state(out_norm_data[TAUT_YES]->at, num_atoms);
            memcpy(dump_before, out_norm_data[TAUT_YES]->at, num_atoms * sizeof(dump_before[0]));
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
            dump_changed_fields(dump_before, out_norm_data[TAUT_YES]->at, num_atoms);
            for (g = 0; g < t_group_info->num_t_groups; g++)
            {
                const T_GROUP *t = t_group_info->t_group + g;
                fprintf(stderr, "T %d mobile=%d neg=%d", (int)t->nGroupNumber, (int)t->num[0], (int)t->num[1]);
                fprintf(stderr, "\n");
            }
        }
''')
anchor = '            pINChI_Aux->nCanonFlags = pCS->nCanonFlags;\n'
assert src.count(anchor) == 1
src = src.replace(anchor, anchor + r'''            if (getenv("NORM_DUMP"))
            {
                int k, ntg = (i ? num_at_tg : num_atoms) - num_atoms;
                fprintf(stderr, "CANON %d atoms=%d groups=%d\n", i, num_atoms, ntg);
                fprintf(stderr, "ORD %d", num_atoms);
                for (k = 0; k < num_atoms; k++)
                    fprintf(stderr, " %d", (int)out_norm_data[i]->at[pCS->nCanonOrd[k]].orig_at_number);
                fprintf(stderr, "\nSYM %d", num_atoms);
                for (k = 0; k < num_atoms; k++)
                    fprintf(stderr, " %d", (int)pCS->nSymmRank[pCS->nCanonOrd[k]]);
                fprintf(stderr, "\nCT %d", pCS->nLenLinearCTAtOnly);
                for (k = 0; k < pCS->nLenLinearCTAtOnly; k++)
                    fprintf(stderr, " %d", (int)pCS->LinearCT[k]);
                fprintf(stderr, "\nTCT %d", pCS->nLenLinearCTTautomer);
                for (k = 0; k < pCS->nLenLinearCTTautomer; k++)
                    fprintf(stderr, " %d", (int)pCS->LinearCTTautomer[k]);
                fprintf(stderr, "\n");
            }
''')
anchor = '                pStrErrStruct, ip->bNoWarnings);\n\n            if (RETURNED_ERROR(ret))\n'
assert src.count(anchor) == 1
src = src.replace(anchor, anchor.replace('            if (RETURNED_ERROR(ret))\n', r'''            if (getenv("NORM_DUMP") && !RETURNED_ERROR(ret))
            {
                int k;
                const INChI_Stereo *st = pINChI->Stereo;
                if (st)
                {
                    fprintf(stderr, "STEREO %d inv=%d trivial=%d\nSC %d", i, st->nCompInv2Abs, st->bTrivialInv, st->nNumberOfStereoCenters);
                    for (k = 0; k < st->nNumberOfStereoCenters; k++)
                        fprintf(stderr, " %d:%d", (int)st->nNumber[k], (int)st->t_parity[k]);
                    fprintf(stderr, "\nSCI %d", st->nNumberOfStereoCenters);
                    for (k = 0; k < st->nNumberOfStereoCenters; k++)
                        fprintf(stderr, " %d:%d", (int)st->nNumberInv[k], (int)st->t_parityInv[k]);
                    fprintf(stderr, "\nSB %d", st->nNumberOfStereoBonds);
                    for (k = 0; k < st->nNumberOfStereoBonds; k++)
                        fprintf(stderr, " %d:%d:%d", (int)st->nBondAtom1[k], (int)st->nBondAtom2[k], (int)st->b_parity[k]);
                    fprintf(stderr, "\n");
                }
                st = pINChI->StereoIsotopic;
                if (st)
                {
                    fprintf(stderr, "ISTEREO %d inv=%d trivial=%d\nISC %d", i, st->nCompInv2Abs, st->bTrivialInv, st->nNumberOfStereoCenters);
                    for (k = 0; k < st->nNumberOfStereoCenters; k++)
                        fprintf(stderr, " %d:%d", (int)st->nNumber[k], (int)st->t_parity[k]);
                    fprintf(stderr, "\nISCI %d", st->nNumberOfStereoCenters);
                    for (k = 0; k < st->nNumberOfStereoCenters; k++)
                        fprintf(stderr, " %d:%d", (int)st->nNumberInv[k], (int)st->t_parityInv[k]);
                    fprintf(stderr, "\nISB %d", st->nNumberOfStereoBonds);
                    for (k = 0; k < st->nNumberOfStereoBonds; k++)
                        fprintf(stderr, " %d:%d:%d", (int)st->nBondAtom1[k], (int)st->nBondAtom2[k], (int)st->b_parity[k]);
                    fprintf(stderr, "\n");
                }
            }
            if (RETURNED_ERROR(ret))
'''))
import re as _re
for pass_, natoms, nrh in (('TAUT_YES', 'num_taut_at', 'num_removed_H_taut'), ('TAUT_NON', 'num_atoms', 'num_removed_H')):
    m = _re.search(r'ret = set_stereo_parity\(pCG, out_norm_data\[%s\]->at.*?;\n' % pass_, src, _re.S)
    assert m, pass_
    n = 'num_atoms' if pass_ == 'TAUT_NON' else 'num_taut_at'
    src = src[:m.end()] + ('        if (getenv("NORM_DUMP"))\n            dump_geometry(%s, out_norm_data[%s]->at, at[%s], %s, %s);\n'
                           % (pass_, pass_, pass_, natoms, nrh)) + src[m.end():]
i = src.index('\nint  Create_INChI')
src = src[:i] + helper + src[i:]
if '#include <stdlib.h>' not in src:
    src = '#include <stdio.h>\n#include <stdlib.h>\n' + src
open(p, 'w', encoding='latin-1').write(src)
PY
python3 - "$w/INCHI_BASE/src/ichimap2.c" <<'PY'
import sys
p = sys.argv[1]; src = open(p, encoding='latin-1').read()
# C's removal of elements that are not stereogenic by symmetry: RMV centre <canonical number> / RMV bond <hi> <lo>
a = '                            if (!RemoveOneStereoBond(at, i1, /* atom number*/ n1 /* stereo bond ord. number*/))'
assert src.count(a) == 1
src = src.replace(a, '                            if (getenv("NORM_DUMP")) fprintf(stderr, "RMV bond %d %d\\n", (int)nCanonRank[i1], (int)nCanonRank[opposite_atom]);\n' + a)
f0 = '    do\n    {\n        nNumRemoved = 0;\n        /*  bonds */\n'
assert src.count(f0) == 1
dump = r'''    if (getenv("NORM_DUMP"))
    {
        int ia, ib;
        fprintf(stderr, "CRANK");
        for (ia = 0; ia < num_atoms; ia++)
            fprintf(stderr, " %d:%d", (int)nSymmRank[ia], (int)nCanonRank[ia]);
        fprintf(stderr, "\n");
        fprintf(stderr, "CPAR");
        for (ia = 0; ia < num_atoms; ia++)
            if (at[ia].parity || at[ia].stereo_atom_parity)
                fprintf(stderr, " %d:%d:%d", (int)nCanonRank[ia], (int)at[ia].stereo_atom_parity, (int)at[ia].parity);
        fprintf(stderr, "\n");
        fprintf(stderr, "CBPAR");
        for (ia = 0; ia < num_atoms; ia++)
            for (ib = 0; ib < MAX_NUM_STEREO_BONDS && at[ia].stereo_bond_neighbor[ib]; ib++)
                fprintf(stderr, " %d>%d:%d:%d", (int)nCanonRank[ia], (int)nCanonRank[at[ia].stereo_bond_neighbor[ib] - 1], (int)at[ia].stereo_bond_parity[ib], (int)at[ia].stereo_bond_ord[ib]);
        fprintf(stderr, "\n");
        fprintf(stderr, "CNL");
        for (ia = 0; ia < num_atoms; ia++)
            if (at[ia].parity)
            {
                fprintf(stderr, " %d=", (int)nCanonRank[ia]);
                for (ib = 1; ib <= at[ia].valence; ib++)
                    fprintf(stderr, "%s%d", ib > 1 ? "," : "", (int)nCanonRank[nl[ia][ib]]);
            }
        fprintf(stderr, "\n");
    }
'''
src = src.replace(f0, dump + f0)
dump2 = r"""    if (getenv("NORM_DUMP"))
    {
        int ia;
        fprintf(stderr, "CTC");
        for (ia = 0; ia < pCS->nLenLinearCTStereoCarb; ia++)
            fprintf(stderr, " %d:%d", (int)pCS->LinearCTStereoCarb[ia].at_num, (int)pCS->LinearCTStereoCarb[ia].parity);
        fprintf(stderr, "\n");
        fprintf(stderr, "CTD");
        for (ia = 0; ia < pCS->nLenLinearCTStereoDble; ia++)
            fprintf(stderr, " %d>%d:%d", (int)pCS->LinearCTStereoDble[ia].at_num1, (int)pCS->LinearCTStereoDble[ia].at_num2, (int)pCS->LinearCTStereoDble[ia].parity);
        fprintf(stderr, "\n");
    }
"""
src = src.replace(f0, dump2 + f0)
d = '                        neigh[j], neigh[k], nNeighMode,\n                        bParitiesInverted, mode, pCS, vABParityUnknown);\n'
assert src.count(d) == 1
src = src.replace(d, d + '                    if (getenv("NORM_DUMP")) fprintf(stderr, "TRY centre %d %d %d ring=%d mode=%d ret1=%d ret2=%d inv=%d len=%d\\n", (int)nCanonRank[i], (int)nCanonRank[neigh[j]], (int)nCanonRank[neigh[k]], nNeighMode == NEIGH_MODE_RING, mode, ret1, ret2, bParitiesInverted, (int)nLength);\n')
e = '                neigh[0], neigh[1], nNeighMode, bParitiesInverted, 0,\n                pCS, vABParityUnknown);\n'
assert src.count(e) == 1
src = src.replace(e, e + '            if (getenv("NORM_DUMP")) fprintf(stderr, "TRY bond %d %d %d %d ring=%d ret1=%d ret2=%d inv=%d len=%d\\n", (int)nCanonRank[i1], (int)nCanonRank[opposite_atom], (int)nCanonRank[neigh[0]], (int)nCanonRank[neigh[1]], nNeighMode == NEIGH_MODE_RING, ret1, ret2, bParitiesInverted, (int)nLength);\n')
c = '                                if (ret2 & (NOT_WELL_DEF_UNKN | NOT_WELL_DEF_UNDF))\n'
assert src.count(c) == 1
src = src.replace(c, '                                if (getenv("NORM_DUMP")) fprintf(stderr, "CALC centre %d ret2=%d parity=%d\\n", (int)nCanonRank[i], ret2, (int)at[i].stereo_atom_parity);\n' + c)
t = '                        nSymmRank1 = pRankStack1[0];\n'
assert src.count(t) == 1
src = src.replace(t, '                        if (getenv("NORM_DUMP")) { int ia; fprintf(stderr, "TIE centre %d %d %d r1", (int)nCanonRank[i], (int)nCanonRank[neigh[j]], (int)nCanonRank[neigh[k]]); for (ia = 0; ia < num_atoms; ia++) fprintf(stderr, " %d", (int)pRankStack1[0][ia]); fprintf(stderr, " r2"); for (ia = 0; ia < num_atoms; ia++) fprintf(stderr, " %d", (int)pRankStack2[0][ia]); fprintf(stderr, "\\n"); }\n' + t)
b = '                                    RemoveOneStereoCenter(at, i /* atom number*/);'
assert src.count(b) == 1
src = src.replace(b, '                                    if (getenv("NORM_DUMP")) fprintf(stderr, "RMV centre %d\\n", (int)nCanonRank[i]);\n' + b)
if '#include <stdlib.h>' not in src:
    src = '#include <stdio.h>\n#include <stdlib.h>\n' + src
open(p, 'w', encoding='latin-1').write(src)
PY
python3 - "$w/INCHI_BASE/src/ichicans.c" <<'PY'
import sys
p = sys.argv[1]; src = open(p, encoding='latin-1').read()
# the removal by known symmetry: the same RMV lines, with a K
a = '                if (!RemoveOneStereoBond( at, i1, /* atom number*/ n1 /* stereo bond number*/ ))'
assert src.count(a) == 1
src = src.replace(a, '                if (getenv("NORM_DUMP")) fprintf(stderr, "RMV bond %d %d K\\n", (int)nCanonRank[i1], (int)nCanonRank[opposite_atom]);\n' + a)
b = '                        at[i].parity = 0; /*  remove parity */\n                        at[i].stereo_atom_parity = 0;\n                        at[i].final_parity = 0;'
assert src.count(b) == 1
src = src.replace(b, '                        if (getenv("NORM_DUMP")) fprintf(stderr, "RMV centre %d K\\n", (int)nCanonRank[i]);\n' + b)
if '#include <stdlib.h>' not in src:
    src = '#include <stdio.h>\n#include <stdlib.h>\n' + src
open(p, 'w', encoding='latin-1').write(src)
PY
python3 - "$w/INCHI_BASE/src/ichicans.c" <<'PY'
import sys
p = sys.argv[1]; src = open(p, encoding='latin-1').read()
helper = r'''
static void dump_bond_parities(const char *when, sp_ATOM *at, int n, const AT_RANK *nCanonRank)
{
    int i, m;
    if (!getenv("NORM_DUMP")) return;
    fprintf(stderr, "BPAR %s", when);
    for (i = 0; i < n; i++)
        for (m = 0; m < MAX_NUM_STEREO_BONDS && at[i].stereo_bond_neighbor[m]; m++)
            fprintf(stderr, " %d>%d:%d", (int)nCanonRank[i], (int)nCanonRank[at[i].stereo_bond_neighbor[m] - 1], (int)at[i].stereo_bond_parity[m]);
    fprintf(stderr, "\n");
}
static void dump_center_parities(const char *when, sp_ATOM *at, int n, const AT_RANK *nCanonRank, const AT_RANK *nRank)
{
    int i;
    if (!getenv("NORM_DUMP")) return;
    if (when[0] == 'b')
    {
        fprintf(stderr, "RANKS");
        for (i = 0; i < n; i++)
            fprintf(stderr, " %d:%d", (int)nRank[i], (int)nCanonRank[i]);
        fprintf(stderr, "\n");
    }
    fprintf(stderr, "PAR %s", when);
    for (i = 0; i < n; i++)
        if (at[i].stereo_atom_parity)
            fprintf(stderr, " %d:%d:%d", (int)nCanonRank[i], (int)at[i].stereo_atom_parity, (int)at[i].parity);
    fprintf(stderr, "\n");
}
'''
a = '        ret2 = SetKnownStereoCenterParities( pCG, at, num_atoms, nCanonRank, nRank, nAtomNumber );\n'
assert src.count(a) == 1
src = src.replace(a, '        dump_center_parities("before", at, num_atoms, nCanonRank, nRank);\n        dump_bond_parities("before", at, num_atoms, nCanonRank);\n' + a + '        dump_center_parities("set", at, num_atoms, nCanonRank, nRank);\n')
e1 = '            ret2 = SetKnownStereoBondParities( pCG, at, num_atoms, nCanonRank, nRank, nAtomNumber );\n'
assert src.count(e1) == 1
src = src.replace(e1, e1 + '            dump_bond_parities("set", at, num_atoms, nCanonRank);\n')
e2 = '                ret2 = MarkKnownEqualStereoBondParities( at, num_atoms, nRank, nAtomNumber );\n'
assert src.count(e2) == 1
src = src.replace(e2, e2 + '                dump_bond_parities("marked", at, num_atoms, nCanonRank);\n')
b = '            ret2 = MarkKnownEqualStereoCenterParities( at, num_atoms, nRank, nAtomNumber );\n'
assert src.count(b) == 1
src = src.replace(b, b + '            dump_center_parities("marked", at, num_atoms, nCanonRank, nRank);\n')
i = src.index('\nint RemoveHalfStereoBond')
src = src[:i] + helper + src[i:]
open(p, 'w', encoding='latin-1').write(src)
PY
gcc -O3 -DNDEBUG -fno-strict-aliasing -w -DADD_AMI_MODE -DCOMPILE_ANSI_ONLY -DTARGET_EXE_STANDALONE \
    -I"$w/INCHI_BASE/src" -I"$w/INCHI_EXE/inchi-1/src" \
    "$w"/INCHI_BASE/src/*.c "$w"/INCHI_EXE/inchi-1/src/*.c -lm -o "$d/bin/inchi-1-dump"
echo "built $d/bin/inchi-1-dump"
