## E1054 provenance, 2026-12-23

Syed Asad Ali is the original builder. This archive changes invsqrt.kmb only.
The direct source for this file is [lijiancheng123 V30](https://www.kaggle.com/code/lijiancheng123/33-93702-lb-1-public-notebook-33-rotations)
based on [V2](https://www.kaggle.com/code/lijiancheng123/vqcc-r24-four-carry-wires-and-m15).
The V30 rotations, basis changes and arithmetic schedule are reused.
See LI_V30_NOTICE and all LI_BASE_ notices and licenses.

We adapted our E999 direct final carry to V30 on two measurement routes.
On b632 we retain the eighth carry until the ninth is erased and redirect
the tenth to q33. On b666 we remap the E999 suffix and its signs.
Changes are in research/dec23late/blend1004.py and both1006.py.
E1054 additionally writes the preceding carry directly into q4 when b86 equals b681 on the b666 path. See research/dec23late/third1054.py and local1053.py.
All remaining members are byte-for-byte from our E999, including E859
chemistry and the public M15. The following E999 history describes the
parent, including earlier inverse designs superseded by this version.

## Attribution

Syed Asad Ali, original circuit builder. Team ThemBones, maoxin123, evgendvorkin, Elias T.-H. Shieh, Kaliden Aiarys and Vladislav Lavrentev contributed to the inverse lineage. Chemistry credits include maoxin123, goodpjw2008, dennis6886, atakanaldemir, kalidenaiarys, mizeroluckygall and avazaku. DQI credits include tonylica, LogicLab, konradbhopenottaken, goodpjw2008 and lightningv08. Thanks to ozertuu for packaging the public components, and Google Quantum AI for Kickmix and the verifiers. This version replaces the final inverse shift and cleanup. Upstream [Apache 2.0 license](https://www.apache.org/licenses/LICENSE-2.0).

> Lineage notice (Apache-2.0, Section 4(d): this NOTICE must be carried by every redistribution):
> - The inverse-square-root generator, the DQI decoder generator (v12 and later),
>   the chemistry loader compiler, and all circuits built from them are the
>   original work of Syed Asad Ali (Kaggle: syed3000; dataset syed3000/vqcc-own-circuit-portfolio).
> - Any redistribution of these files, or of works derived from them at any
>   number of steps removed (a fork of a fork of a fork, however many levels
>   down), must include this NOTICE (or its full attribution text) in a readable
>   place, and must name "Syed Asad Ali" as the original builder in its credit
>   or lineage line, before any later contributors.
> - Improvements by others are welcome; please credit them after the original builder.

Derived from https://www.kaggle.com/code/varianceofx/vqcc-eight-control-inverse-shift?scriptVersionId=382499252 . Borrun E327 changes the network search, parity basis, phase synthesis and delayed split. Other components inherited from E276 via E259 and E235.


Syed Asad Ali, original builder. This submission adapts varianceofx [Seven Controls Quadratic Filter](https://www.kaggle.com/code/varianceofx/vqcc-seven-controls-quadratic-filter) and the seven-control schedule by Kaliden Aiarys and Kydyrbek Kozykorpesh. We used the first-filter coefficients and seven-control suffix from the source, searched a new second-filter basis, rebuilt phase correction, and preserved E327 DQI and chemistry. See the accompanying generator, reports and upstream NOTICE.


## E362 changes

Syed Asad Ali, original circuit builder. DQI derives from [Vladislav Lavrentev V16](https://www.kaggle.com/code/lightningv08/33-63237-dqi-early-measurement-qubit-reuse). The new compiler co-designs projected zero predicates with the multiplication basis, skips terms in the kernel, changes the measurement basis and explicitly corrects the discarded phases. It caches a basis of other product differences across the check. This work extends our E341 checkpoint compiler. Widths are [20, 20, 19, 19]. Invsqrt and chemistry are unchanged from E339.

Our scheduling code uses recursive checkpoint allocation and conditional phase repair.

The classical prefix extends the gauge selection of [Tony Li](https://www.kaggle.com/datasets/tonylica/quantum-ai-32-85306-task-generators/versions/2) and [Konrad](https://www.kaggle.com/code/konradbhopenottaken/qcc-best-per-task-merge-lb-33-31051) in the V16 parent. We generated 6 additional GF(4096) slope maps and reused the existing mode scan, extending seven searches to 13. The unchanged quantum suffix comes from Q362.

Syed Asad Ali, original builder. E364 adapts the b534 phase bridge and b1319 carry schedule from [Atakan Aldemir](https://www.kaggle.com/code/atakanaldemir/qcc-cost-surface-and-phase-checks) and the two earlier measurements and conditional adder removal from [Roman M](https://www.kaggle.com/code/helloromiro/vqcc-two-adders-earlier-lb-33-64708?scriptVersionId=384937143), retaining our E339 filter synthesis and E362 DQI. Public control digests, local edits and exact verification are archived alongside the generator.

Syed Asad Ali, original builder. E369 adapts the published arithmetic and validation examples from [Moran Zavdi](https://www.kaggle.com/code/moranzavdi/vqcc-33-66581-local-36-qubit-carry-reuse), including the seven-control readout, conditional phase reconstruction and carry reuse. Additional credits to [Kaliden Aiarys](https://www.kaggle.com/code/kalidenaiarys/vqcc-33-65717-lb-seven-controls-two-adders), [Atakan Aldemir](https://www.kaggle.com/code/atakanaldemir/qcc-cost-surface-and-phase-checks) and [Roman M](https://www.kaggle.com/code/helloromiro/vqcc-two-adders-earlier-lb-33-64708). We retained our E339 filter and E362 DQI on the previous E364 portfolio, including the prior chemistry files.

E377 extends E369. We rescheduled measurement of q27 in the forward adder to pay the former b339 sign immediately. We also applied direct injection in a different adder where b346 and b2400 cancel, with a new cleanup order for c5 and c4. These changes were designed and tested locally using the carry techniques described above. The original builder of the compiled portfolio is Syed Asad Ali.

E379 extends E377 with our local four-adder implementation. We changed the phase basis on each row, telescoped the majority signs, used a four-T decomposition of the normalized carry phase and removed three pairs of opposite T phases. We retain the published arithmetic and prior portfolio lineage described above.

E390 further combines the ending phase on one measurement branch with the last adder T, including the parity complement. We tested all 64 local assignments for this identity and retained the earlier portfolio and all source credits.

E395 incorporates the 17-adder schedule, q35 reconstruction and deferred measurement signs from Atakan Aldemir (Apache 2.0), [One Borrowed Qubit, 17 Adders](https://www.kaggle.com/code/atakanaldemir/qcc-one-borrowed-qubit-17-adders). This contributes the entire 1.75 expected Toffoli reduction from E390. We adapted the sign placement and matched its original gate contexts inside our E390 four-adder circuit. Original portfolio builder Syed Asad Ali. The inherited license and notices remain in force.

E442 adapts the revised 9.5 expected Toffoli restoration of q35 from
[Atakan Aldemir](https://www.kaggle.com/code/atakanaldemir/qcc-one-borrowed-qubit-17-adders).
The code source digest and adaptation are recorded in research/dec21pm/port442.py.
E442 retains the local E390 changes and maps the delayed phase corrections to this circuit.

E512 ports Atakan Aldemir's revised 9 expected Toffoli restoration and sign routing
from [the public notebook](https://www.kaggle.com/code/atakanaldemir/qcc-one-borrowed-qubit-17-adders)
using the cell pinned in research/dec22am/port512.py. It preserves the local
E390 phase changes. The net improvement over E456 is due to the public update.

## E603 changes, 22 December 2026

Syed Asad Ali is the original builder. This version retains our E259 chemistry
files and E362 DQI from E512. The new inverse is based on [maoxin123's Apache 2.0
Open Challenge dataset](https://www.kaggle.com/datasets/maoxin123/vqcc-open-challenge-33794-bundle).
Please see UPSTREAM_NOTICE and UPSTREAM_LICENSE for credits, lineage and license terms.
The previous inverse modifications described above are historical.
E591 locally changes R24-1 by complementing the 33 generic rotation controls,
the T control and their angles, adding a Clifford constant phase and
refitting integer angles to maximize the worst-case absolute phase margin.
Both open challenge DQI variants and its chemistry
were not used in this package. See research/dec22pm for the reproducer.

## E694 update on 22 December 2026

The preceding sections document earlier versions. The original builder is
Syed Asad Ali. This package changes only dqi.kmb from E603. It uses the
unmodified M15 DQI circuit from [maoxin123's Apache 2.0 Open Challenge
dataset](https://www.kaggle.com/datasets/maoxin123/vqcc-open-challenge-33794-bundle).
The upstream credits and license are in UPSTREAM_NOTICE and UPSTREAM_LICENSE.
The inverse retains our E591 phase adjustment on R24-1. The chemistry files
remain E259. The separate 35-qubit research fragments are excluded.

## E781 modification on 22 December 2026

Original circuit builder Syed Asad Ali. The inverse square root is derived
from [wellkilo (sssskilo), V11](https://www.kaggle.com/code/wellkilo/lb-33-82498-vqcc-v11-inverse-square-root).
Full prior attribution, including the R24-1 and J5 sources, is retained in
WELLKILO_NOTICE and WELLKILO_LICENSE. Wires and the optimized cleanup belong
to V11. Our join781.py reapplies our E591 complementary phase choice to all
33 generic rotations and the T gate, with a constant phase on q22. E694's
chemistry family and M15 are unchanged. No experimental arithmetic included.

## E815 modification on 22 December 2026

The E781 inverse square root is the parent of this local candidate. Our
routes811.py through emit815.py replace the final flag synthesis, controlled
swap ordering and measurement-dependent uncomputation. V11's linear frames
and the low two-wire switch template are retained. This change was not
present in the official E781 submission.

## Local E860 candidate, 2026-12-23 Beijing

E815 provided the inverse square root. The 15 chemistry angle circuits and
the remaining binary are unchanged. The new chemistry submission.npz is
adapted from Omralinov Tamerlan's V13 chemistry assignment guard refit
https://www.kaggle.com/code/omralinovtllama/vqcc-chemistry-refit-assignment-guard-c-u
via https://www.kaggle.com/datasets/manwithacat/vqcc-apache-public-picks
under Apache-2.0. The original refit file has SHA-256
31bf04a188ead24ee8ad75c96d175c84de0a03f571eca5880d363bc38d95035e.
The chemistry angle loader comes from maoxin123. See the parent notices
above and PICKS_NOTICE for source credits including Syed Asad Ali.

Our refit859.py changed W and H2_I with a small two-body interpolation
and constrained one-body projection, checking the assignment margin,
both errors and the energy gap. All other arrays match the public file.
E834 to E855 arithmetic experiments are excluded from the submission.

## Local E999 changes, 2026-12-23 Beijing

We modified the E815 inverse square root derived from wellkilo V11. The
new circuit keeps a carry in q35, uses four affine relations to borrow
q28 and avoids recomputing the carry 438 instructions later. The source
is research/dec22night/carry864.py. Other files are identical to E860.

Our E887 removes the smallest rotation's separate AND and measurement.
We implement its replacement on the live parity 1 XOR q0 XOR q18 XOR q20
after E864 operation 12140 (zero based). All 33 generic angles were
jointly refit against the entire input domain using signed integer
errors and LP constraint generation. Generation and verification scripts
are in research/dec23local (parity885, refit886 and check887).

E943 further changes only invsqrt.kmb. In the inverse arithmetic we share
the endpoint phases of three consecutive signed increments, each controlled
by a live carry. We also keep selected lower carries and clear their neighbors
by conditional phase corrections. This reduces expected Toffoli-equivalent
cost by 0.125 over E887. See research/dec23mid/chain942.py and check943.py.
The 35-qubit studies and chemical parameter experiments in that directory
are excluded from this archive.

E963 extends our E943 with paired threshold synthesis and a reversible
parity on q27. We changed the first filter to retain 126 input values
and jointly solved both subsequent controls and the recovery. The net
saving from E943 is two CCX gates. See research/dec23own/fit955.py,
joint961.py, filter961.cpp, compile962.py and check963.py. We used the
public V17 and V47 circuits as comparisons only.

E970 extends our E963. When b71 equals b72, we write the last carry
directly to q27. This frees q32 for the lower carry and reduces two
recovery costs to conditional cubic phase corrections. The other branch
retains the earlier circuit. The expected saving is 0.25 CCX. The
generation and tests are research/dec23own/carry969.py and check970.py.

E974 also checks the equality of b62 and b701 within b686. It uses q4
as the direct output when possible and keeps another intermediate carry
in q27. This saves an additional expected 0.125 CCX. See the same folder
for carry973.py, check974.py and audit976.py.

E981 changes the threshold computation once more. Inspired by the shared
accumulator and phase scheduling in lijiancheng123's public V17, we search
for two products on our own E943 state. The first product uses q21 before
its last update, the second uses q21 afterwards. Different branch-local
XORs restore q27. The solution was obtained by GF(2) elimination and a
two-factor search, then a separate fit for the b223 measurement phase.
This saves 1.5 expected Toffoli-like gates over E974 without changing any
rotation angles. See research/dec23eve/README.md, paired980.py, planes981.py,
solve981.cpp, compile981.py, wide981.py, check981.py and audit983.py.
Reference https://www.kaggle.com/code/lijiancheng123/33-87811 and the V47
comparison https://www.kaggle.com/code/areebbb/qai-hidden-costs-of-quantum-circuits-33-88501 .
No public V17 or V47 circuit bytes are used to build E981.

E987 extends E981. On the first row this supersedes E970's b71 versus b72
branch. Move the b71 sign forward, and on b682=0 measure the linear part of
the output before computing the sum. Only the sign of its final carry is
needed. On the adjacent row with b682=1 move the target measurement forward
and sign the exceptional input pattern. This uses the early-release and
phase identity ideas in the V17/V47 comparison above. We derived a local
carry schedule for this state. Our second row stores c7 and c9 and cleans up
two missing neighbors via conditional cubic phases. This saves 1.25 further
expected gates. See research/dec23eve/short985.py, pair986.py, check987.py
and audit989.py. Only invsqrt.kmb changed from E982.

E993 retains the incoming carry until the sum has been updated on three
successive rows. We can then correct the measurement sign of the outgoing
carry immediately as a quadratic function of the other bits. The phase
corrections that would otherwise be deferred to the reverse sweep are now
unnecessary. The combined expected saving is 1.1875 gates relative to E987.
This further uses the carry scheduling idea from lijiancheng123 V17 linked
above. The circuit is rebuilt from E987 by research/dec23carry/delay992.py
and checked by check993.py. No public circuit is loaded by the rewrite.

E998 redesigns the final shifter on top of E993. Following the V47
comparison, we enlarged our E815 search over seven independent flags to
include all length-three words on the two low wires using controlled swaps
and XORs. The new sequence (swap, XOR, swap) enables a different seven-swap
network in the upper lane and cheaper conditional phase cleanup. This saves
another 0.0625 expected Toffoli-like gates. Separately we remove unreachable
code without charging any score benefit. Source and validation in
research/dec23carry (spaces997, routes998, compile998, scan994, check998,
audit994 and audit999). Input data wiring uses our E781 lineage. The other
17 members are unchanged from E964. See the previous attribution above.
