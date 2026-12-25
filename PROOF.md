# Proof of the first-passage enclosures

## Fixed model

The input rises from 0 to 1 V in 10 ps, then stays high. Time zero is the beginning of the ramp. One may prepend a constant equilibrium trajectory at the chosen DC root without changing the state at ramp onset or the measured delay. Supply is 1 V. Each output has 1 fF to ground. For inverter stages, sources and bodies are at ideal rails. See the mixed path extension below for moving sources. Device sizes, diffusion geometry and constants include L/W = 45 nm/1 µm, AD = 1e−13 m², PD = 1.3 µm, PERMOD = 1 and 300.15 K. Effective channel dimensions are 17.5 nm by 990 nm. The numerical inputs are given in [params.inc](params.inc) and the [device ledger](MODEL.md). Only this specialization is claimed.

Each n or p gate independently sees its driving node **plus** a constant in [−W,W] in physical volts. This is an ideal series voltage source. Its current, including displacement, loads the driving node. The physical drain and gate terminal laws in device.h use the fixed BSIM4.8.0 conventions, with acting-drain impact current and exchanged channel tunneling currents in reverse operation. In addition to the two drains, each nonfinal output carries both gates of the next inverter. The quasi-static specialization used here has no dynamic NQS channel, gate resistance or body network. The public PTM card itself switches gate and body resistance on (RGATEMOD=RBODYMOD=1) and gives RSH=5. We set all three to zero. RDSMOD=0 retains the intrinsic bias-dependent series correction. There is no external resistance here requiring additional source or drain voltages. No independent voltage state belongs to the series offsets. A different geometry, selector, parasitic network or card would need a fresh audit.

Use progress x_i = 1−V_i at odd stages and V_i at even ones. x_0 is the input. For stage i the driving device is n at odd i, p at even i. Its normalized drop and gate are 1−x_i and x_(i−1) plus a signed offset. The opposing device uses x_i and 1−x_(i−1) plus its own signed offset. All currents below are positive out of a node into the normalized device. Reflecting KCL gives drive minus opposition for the drain injection and opposition minus drive for the gate injection on row i−1.

With this convention, dQ/dt=F in fC, mA and ps. The load and signs give the comparison charge derivative row

    L_i v_(i−1) + (1+A_i+B_(i+1)) v_i + R_(i+1) v_(i+1) = F_i .

The pair of transistors supplies A = ∂Qd/∂drop, L = −∂Qd/∂gate, B = ∂Qg/∂gate, R = −∂Qg/∂drop, summed over the two devices. Terms indexed N+1 vanish. v_0 is the prescribed one-sided input slope. No symmetry of the charge matrix is used.

### Gate additions and branch audit

In the charge-thickness model put U = drive, t = normalized channel drop, z = 1−t/2+ε/U, C = channel centroid capacitance, b = AbulkCV. The normalized intrinsic gate charge is

    Qac0 + Qsub0 + C U [1 − (t/2 − t²/(12 z))/b].

This follows by subtracting the bulk charge before adding the two offsets Qac0 and Qsub0. They use the accumulation centroid, with the corresponding Debye length and doping-scaled ACDE. The implementation adds both voltage-dependent overlaps and gate-body overlap. Ig includes both edge currents, both channel fractions and accumulation and inversion gate-body tunneling. The sum of the channel numerators is d(1−exp(−d))+0.0002 with d the effective channel voltage. Bounds on individual fractions at zero follow by integrating t exp(−t) and (d−t)exp(−t) from 0 to d. No artificial minimum conductance is added. The physical source and body coincide. Only drain leakage has a nonzero cubic body factor, evaluated monotonically at the two normalized drop endpoints as derived in [MODEL.md](MODEL.md).

Several switches require separate treatment.

* At normalized drain drop zero the acting source and drain exchange. At literal ε=10⁻²⁰ V the source partition at t=0 is 1/(2z²), the drain partition is 1−1/(2z²). This gives a downward charge step versus physical drain voltage, even though its size is far below simulation resolution. The gate charge is continuous there. Even after removal of this step, the change of acting body voltage can give different one-sided slopes. A global C¹ charge is unnecessary for the argument below.
* The CLM choice at excess voltage 10⁻¹⁰ V, the short-channel exponential floors, impact ionization, GIDL exponent, junction exponent and tunneling cutoffs are treated as possible current jumps. For example the CLM factor uses log(1+C·diff/Va)/C on one side and log(1+large/Va)/large on the other. Branches need not agree. The continuous core extends the first formula, with the second minus the first enclosed separately wherever it can occur. No mean-value bound differentiates through a current step. Other clipped branches use a hull of the allowed values. Poly depletion uses a positive part followed by a quadratic loss. Square roots, branch assumptions, logarithms and divisions are guarded in the evaluator. Equivalent rationalized forms are used where direct subtraction is ill-conditioned.
* Let H use ε=0. H is continuous across exchange, piecewise smooth and Lipschitz. For z≥1/2, 0≤t≤1, changing z by ε/U changes either partition by at most 26ε/U (differentiate the displayed functions in device.h), and the gate fraction by at most ε/(3bU). Here b>1 and C<0.61 fF. Thus |Q−H|∞ < 10⁻¹⁸ fC including both transistor pairs. H retains the nonlinear charge and all overlaps.

### Voltage box and arithmetic

The grid covers normalized drops [−38/256,1+38/256] and gates [−46/256,1+46/256], 115,536 rectangles per polarity. The paths use the strict interior (progress between −.148 and 1.148 V, with additional room on gates for offsets). Each rectangle lies on one side of exchange. Queries include both modes if the drop straddles zero. The atlas is recomputed on every checker invocation.

interval.h uses outward binary64 arithmetic assuming nearest, gradual underflow, correctly rounded basic operations and sqrt, and no contraction. Physical decimals use adjacent floats. Exp uses ln 2 reduction and degree 16 with |r|<.35, remainder <10⁻²¹. Log uses twice the atanh series through degree 25 with |z|<.18 and tail <10⁻²⁰. The ln 2 bracket follows from the series at 1/3 through degree 39. MINV atan uses the alternating series through degree 15. See audit.py for the rational tests.

dual.h encloses a function, its two partials and its value at the rectangle center. Only continuous functions are tightened by the center and partials. For t = satFrac(d,s,δ) the smaller root satisfies s t²−(s+d+δ)t+d=0, so dt = (1−t)(dd−t ds)/sqrt((s−d−δ)²+4δs). The grid stores the two charge gradients, complete gate current, and drain current with a separate centered core. A query uses a union of closed cells or blocks. It can restrict the core on a boundary cell by its slopes times the distances to the center, always retaining the full correction. Quantization to a cell is an enclosure throughout the cell. Neither interpolated currents nor samples enter the proof.

For each device take the minimum of A−|L| and the minimum of B−|R| across cells separately. Summing the n and p minima with the shunt (gate contribution only if negative) proves uniform strict row dominance with margin m>1.50 fF, including any one-sided slopes and averages along segments. For fixed input and offsets, subtract H at two states and use the row of greatest absolute voltage change. This gives an inverse Lipschitz bound 1/m in the max norm. Local inversion on open boxes follows from injectivity and invariance of domain. Equivalently extend H by clamping coordinates to the box and adding a large positive diagonal times the excess. The same dominance proof works for the extension since each clamped difference scales one column by a number in [0,1], and the added diagonal replaces the lost diagonal. The extended image is closed and open. This clamping construction concerns the inverter box only. For the mixed path, a ball of radius r inside the constrained domain maps over a ball of radius mr by the segment estimate on the boundary and invariance of domain. The strict interior reserves suffice for the local inverse.

### Initial state, existence and scope

dc.h brackets every progress coordinate in [5·10⁻⁸, .0002] V. It checks strict inward current signs at both faces, including the next gate currents or an unloaded end. The enlarged gate range also contains the exact 0 input. The drain boxes between those faces and the corresponding driven drops stay off exchange and off all discontinuous guards (test_dc). Thus the DC current map is continuous there. The multidimensional intermediate value theorem supplies at least one equilibrium for each fixed offset vector. Every such root in that box is covered. No assumption of global DC uniqueness.

Define a continuous proxy X by H(X,u)=Q(x,u) for a literal charge solution. By dominance, |X−x|∞ < 10⁻¹² V with ample reserve. For a continuous voltage trajectory this argument applies up to any first exit, which the strict interior bounds preclude. It also applies to local equal-charge switches between adjacent modes within the box. There is no permission to jump to remote voltages outside the model domain. Absolute continuity of charge and the Lipschitz inverse make X absolutely continuous. At almost every time its derivative satisfies the displayed comparison row with H slopes at X and actual currents at x. The normalized drain drop has derivative zero almost everywhere on its zero level set, so either adjoining tangent formula gives the same derivative along the trajectory there. For the upper stack transistor the drop is 1−X−S, so X and S may both be moving.

More generally take charge H and allow the closed convex hull of all branch-limit currents at voltages within 10⁻¹² V of the proxy. The checker encloses even independent choices for each terminal by padding both normalized arguments by 2·10⁻¹² V, in addition to the entire offset range. In charge coordinates this inclusion has nonempty compact convex values, locally bounded and upper semicontinuous (finite closed branch graphs on a compact neighborhood and continuous inverse). Local existence follows by Euler polygons, compactness and convexity, or the standard existence theorem for differential inclusions. Bounded charge velocity gives continuation through the checked horizon. This is a nonvacuous guarantee. For example it covers a single-valued convention with H and currents locally averaged within the padding near cutoffs. One can leave the DC box unchanged using a Lipschitz cutoff inside the open continuity neighborhood of that box. With Lipschitz currents the charge ODE is locally unique for each chosen start.

The inclusion covers any literal branch solution with absolutely continuous charge under the stated local interpretation. Existence and uniqueness for the **literal discontinuous selection** at every guard are not inferred. A first passage for the proxy or a continuous voltage is the first half hit. For small equal-charge jumps in literal voltage take the infimum of times reaching or passing half in the indicated direction.

## Bands and elimination

On ordinary time slabs the observations are X_i and, for paths, Y_i=X_i+a_i X_(i−1)+b_i X_(i+1), with (a,b)=(3/16,5/32), final (5/16,0). Every face is linear on its slab. The checker starts the proxy in [0,.000201], derives Y, and reads only endpoint bounds. The hull of endpoints covers the entire linear piece. At a face substitute the range of that one face and intersect adjacent ranges using the observation identity. Endpoint projections may tighten the start for the next slab. They remove only states already impossible.

Elimination from either end gives an adjacent velocity p−k v_i. For example eliminating the left predecessor from a row of diagonal D gives

    p_new = (F−L p)/(D−L k),    k_new = R/(D−L k).

Swap L and R for the other direction. All pivots must be positive. If the two neighbors have messages (p,k),(q,h), then

    v_i = (F−L p−R q)/(D−L k−R h)
    Y_i' = s F + (a−s L)p + (b−s R)q
    s = (1−a k−b h)/(D−L k−R h).

The small differences in the second line eliminate most of the capacitive feedthrough. Reusing outer messages with broader voltage intervals is safe. A candidate is accepted only with strict inward derivative on every possible face throughout the slab. Empty intersections can skip a face. This is also a barrier proof for the inclusion. At any active face the strict sign persists locally for nearby admissible states and times by compactness of branch limits. Integrating the slack inequality excludes a first outward exit, including when a slack starts at zero. At a knot use the appropriate one-sided input rate. The same argument works in the phase variable below.

## Overlapping moving sections

For N>1, first cover the time interval from the start through passage of (5X₁+3X₂)/8 above ℓ, where ℓ is the binary64 value of .50000000001. Hull every possible contact slab, including its time and the projected state. Require all contacts to be after the ramp and the final output below half on the entire prefix. Input and supply are then constant. For k=1 through N−1 take x=X_k, y=X_(k+1) and use r on the moving section

    (1−r)x + r y = ℓ.

Start at r=3/8 for k=1 and at zero thereafter. At r=1 the next pair starts on exactly its r=0 section. These are state-dependent time changes, with no assumption about crossing times of nominal solutions.

The checker projects the section relation both ways, then tiles the longer active interval and projects again. At fixed voltage faces recompute the relevant neighboring currents. After elimination write x'=p−a y', y'=q−b x' with physical time derivatives. Put

    U=p−a q, V=q−b p, J=1−a b, B=(1−r)U+r V, D=x−y.

Strict positivity of J, D and B is checked. Differentiation gives

    dt/dr = D J/B,    dx/dr = D U/B,    dy/dr = D V/B.

For a neighbor with message h−l x' use D(h J−l U)/B, similarly on the right. For more distant faces multiply the physical velocity by the enclosed clock rate. Each numerator and denominator before multiplying by D is separately affine in p, q and r with other quantities fixed. Positive denominator permits endpoint tests successively on those three variables. Correlations with other factors may be relaxed. Taking the hull over tiles proves the stated bounds. Compactness and positivity give a forward clock with finite duration through each slab. The moving voltage faces are checked against derivatives in r. At joins the section constraint narrows the endpoint bounds.

For an extra clock bound, clock.h also integrates the derivative of t+λ(r)D. λ is any continuous piecewise linear function vanishing at the desired endpoint. The integrand is

    D [(J+λ(U−V))/B + λ'].

Enclose it on every tile as above. Add λ(start) D(start) to the sum and intersect with the plain time integral. The backward fit only selects binary64 coefficients and carries no correctness assumptions. Repeat for the guaranteed below-half prefix. All complete previous windows and this prefix give the lower time. At r=1 the last output is at ℓ, strictly beyond half after the voltage reserve. The upper time uses the entire last window. Finally subtract 5 ps for the trigger.

## Remote rows and replay cost

The initial time sweep has a fixed slab cap with two linear passes and constant work per face. In phase k keep rows max(1,k−5) through min(N,k+5) plus the two adjacent rail boxes. Freeze earlier rows near one and later rows near zero. rails.h proves each remote parity, orientation and end type once for the widest offset domain. It checks by induction that the messages in either direction remain in |p|≤P, 0≤k≤.45, with P=.025 on the high side and .0085 on the low side. The zero boundary messages qualify. On each slab the outgoing message from the active region and the corresponding boundary voltage must also fit. Thus each remote face sees two messages from the proved sets. Substitution gives strict inward physical velocity at each rail-box boundary with positive pivot, hence also inward in phase. A newly retired row must fit its rail box and a reactivated row starts with the entire rail interval.

At most eleven moving rows, two boundary messages, a bounded tile count and a fixed phase grid per stage suffice. Storage of proof controls and total interval work are O(N) for fixed grids. The original clock stores one section. The additional clock below retains a history of the active tubes, with bounded arrays for up to 32 stages. There is no enumeration over the joint parameter box. These are cost bounds for this checker. Success for arbitrary longer paths is a separate question.

## A signed charge potential across the full path

The slab integral used here is independent of the D correction. Both bound time on the same trajectories. The checker intersects their answers. This new bound uses **charge values**, avoiding division by the enclosure of a derivative of charge in its leading term. The proof of the voltage tubes and positive section speed is still needed.

Use the progress convention above, and fix additive constants in H by taking the shunt term X_i. A driving transistor contributes −Qd to H_i, Qg to H_(i−1), Id to F_i and −Ig to F_(i−1). The opposing device contributes with the opposite signs. Omit all terms on the ideal input row. The gate arguments are normalized, so p-channel offsets have the sign opposite to their physical offsets. In H use the continuous comparison model at the proxy and the **same** offsets used in F. The current may vary in the hull of the stated branch and voltage perturbations. It may not change the fixed gate offsets. All state and gate pads are outward.

Write each slab in a local variable s from 0 to 1, with T = dt/ds. On a rotating slab the checked T range is the sector clock interval divided by M. On the starting time grid use 1/m until the earliest possible contact. After that, truncate the trajectory at the first section contact, holding charge and time fixed for the unused parts of the time grid. The checker permits T in [0,1/m] on the ambiguous slabs. It uses constant weights there, so no H values are required at the held state. The current multiplying zero can be any value from the slab enclosure. Slabs wholly skipped need no continuation of the physical trajectory.

Choose any continuous vector of piecewise linear coefficients λ on this concatenated grid. Let A and B be the values at a slab's ends, d = B−A, mλ = (A+B)/2. In normalized coordinates integrate

    d(t + λ·H)/ds
      = T (1 + mλ·F) + d·H + (s−1/2) d·(T F).

The last term has integral bounded in magnitude by 1/4 times a bound on |d·(T F−C)|, since C is any constant vector and the absolute linear factor integrates to 1/4. In potential.h the constant uses a midpoint drain current times the midpoint rate and zero gate current. The earlier two terms are affine in T with the instantaneous state and offsets held fixed. Therefore the hull at both endpoints of T suffices, with no assumed independence. The result telescopes on summation. Add A_initial·H_initial and subtract B_final·H_final using the same evaluation at zero rate. This gives elapsed time to r=1, independent of the absolute values of the charges or the accuracy of the selected weights.

### Keeping the offsets constant

On each voltage rectangle write each of Id, Qd and Qg as

    c + a (drop−drop0) + b (gate−gate0).

Here a,b are arbitrary binary64 slopes (selected at a central cell) and c is a rigorous interval, separately for each quantity. For each cell with center u,v use the enclosure at the center minus a(u−drop0)+b(v−gate0), plus the two **differences** between the cell partial intervals and a,b times the restricted displacements from u,v. Take the hull across all intersected cells. For drain current apply this only to the smooth core and include the complete correction over each cell. For Ig take the whole cell enclosure. This only uses mean values on the single smooth side inside each cell, including limiting faces, and covers both sides at zero. The original atlas stores the exact-center enclosures of the two comparison charges for this purpose. Rounding between the chosen drop and gate origins and the progress midpoints is included. For F include the linear effect of the current pad again, since the affine variables refer to proxy voltages.

For the first two terms in the integrand use T₀ equal to the midpoint of the enclosed T. Preserve a linear coefficient per independent offset for

    T₀ (1 + mλ·F) + d·H.

At either endpoint T add the term (T−T₀)(1 + mλ·F), allowing this small correction to use the full offset interval. Combine **all** coefficients multiplying each voltage before ranging the voltages on the current slab. Keep the first offset coefficients across slabs and boundary terms. Only at the end multiply the summed intervals by their offset ranges. A common choice of sign thus applies through the whole path to the retained part. Taking a hull over rate endpoints is legitimate because this retained offset term is identical at both. Nonlinear remainders, ignored correlations and the centered drift term are paid for at every slab. The diagnostic gross width is the sum of widths before the across-slab cancellation. It is not a claim about attainable extrema.

### Selection of coefficients and terminal correction

For orientation, M₀ denotes a midpoint charge Jacobian and K a midpoint current Jacobian, omitting the very small gate-current derivatives. Solve approximately backwards for

    M₀ᵀ (B−A) + T₀ Kᵀ (A+B)/2

to be zero, or parallel to the section normal, with A·F near −1 on the moving grid. At the terminal plane use a multiple of the inverse-transpose image of its normal. None of these numerical fits, including the normalization, is used as an equality in the proof. Only the selected binary numbers enter the outward interval evaluation. The fit sets entries outside the current rows k−3 through k+4 to zero, intersected with 1 through N. On a backward step this can leave a nonzero end coefficient at k+5. Accordingly the checker includes the transistor pair at k+6 when present, using the certified remote state there. Analogous ranges cover the terminal and starting terms. The initial time sweep uses coefficients only on rows 1 through 5. No long-range truncation error estimate is needed for an identically zero weight.

All earlier sections and the original time grid have excluded the output hit. On the last moving grid y = ℓ−(1−r)D. The code adds up the maximum durations of slabs where this formula can reach half minus the reserve, then subtracts [0,that sum] from the new elapsed-time estimate. To justify a suffix bound it also checks every slab after the first possible hit, or equivalently one may use the monotone lower bound on (1−r)D from a common positive minimum D. The direct suffix implementation is used below. Finally subtract 5 ps.

## Mixed path extension

Only the last two stages change. At N−1 a NAND2 has its other input high. At N a NOR2 has its other input low. In each, the stack is in the driving polarity. One path-controlled transistor sits at the output end of the stack. Ten parallel unit transistors connect its source to the driving rail, all with gates held on. The opposite polarity has the path transistor and one extra off transistor in parallel. Thus the stack is a series circuit with a dynamic internal node. Each unit is a separate instance of the fixed geometry. The rail-leg sizing is a design choice. There are 2N+22 independent offsets including every gate in both rail groups and both fixed off devices. The input controls the same two gate loads as in an inverter. Fixed inputs are ideal. Add a 1 fF shunt on each internal node.

The body of **each** device follows its own source (isolated well for the path device of a stack). This is an important restriction. The card implementation with external Vbs=0 does not certify a conventional shared substrate with body bias on the upper transistor. Use S for distance from the driving rail in the normalized sign (physical V for NAND, 1−V for NOR), P for previous progress, X for output progress. The upper transistor sees drop 1−X−S, gate P−S plus its own normalized shift. Each lower transistor sees drop S and gate 1 plus its shift. The extra parallel device sees drop X and gate equal to its shift. The internal charge and current are

    H_S = S + sum Qd_lower − Qd_upper − Qg_upper
    F_S = Id_upper + Ig_upper − sum Id_lower .

Source plus body accounts for the negative of drain plus gate by conservation. In the two path rows, augment the ordinary opposition by the fixed off drain, leaving its gate out of the previous row. Only the path transistor contributes gate terms there. The current arguments of the upper device can move by two proxy errors, hence the 2e−12 reserve.

Use A,L,B,R of the upper device alone. Its charge on rows X,P has partials A−L and R−B against S. Write

    Z = 1 + sum A_lower + A−L+B−R
    S' = F_S/Z − (A−R) X'/Z − (L−B) P'/Z .

Substitution updates the two diagonal, two cross and two current terms of this link, keeping the path tridiagonal. Each pivot Z is checked. On a face of S, recompute the link there, form the neighboring messages and substitute the solved X' and P' back in this equation. On a phase slab multiply its enclosure by the positive clock range. A single interval enclosing the sum over equal-geometry lower devices divided by their count is sufficient. No equality of their independent shifts is assumed. The signed potential is evaluated on the original rows, with zero weight on the two internal rows. Affine coefficients keep the path gate offsets. The extra fixed-gate offsets and internal source voltages are enclosed locally.

### Existence, rail checks and scope for the extension

Before eliminating S, the upper device contribution to diagonal minus sum of absolute off-diagonals on the X row is A−|L|−|A−L|, equal to 2 min(0,L) since A≥|L|. The P row has 2 min(0,R). On S it is 2 min(0,A−R)+2 min(0,B−L). The grid checks lower bounds for these expressions. Each path row includes at most one X and one P contribution and has its 1 fF shunt. S also has its shunt and ten strictly positive lower drain diagonals. The strict dominance argument applies on the convex domain additionally constraining the normalized drops and gates of the stack. Only local inversion inside that open domain is needed. Strict interior bounds on all transformed arguments keep the trajectory away from the boundary. The comparison charge discrepancy is below 1e−17 fC even on the summed terminal rows (sum the per-terminal regularization bounds). The same 1e−12 voltage reserve suffices. The DC signs are checked with **unreduced** currents including F_S, with every coordinate including S in the small positive DC box. Every relevant combination is covered by ordinary rows, the inverter feeding the NAND, the NAND feeding NOR and the NOR itself.

When these stages are outside the active window they are necessarily on the low-progress side. Expand S into a separately tested symmetric box. The remote induction tests three additional row types, with source faces on both stack types. The interface messages and rail faces use the reduced links. Neither a switched path nor an internal state is discarded on entry to the active region.

### Details of the final replay

* The application of the charge potential repeats the rate-endpoint computation on each section tile as well as on the full slab. On a tile restrict the two progress variables and use the hull of the eight checked clock vertices multiplied by the same enclosure of D, divided by the section count. The retained affine offset and the coefficient vector are shared by all tiles. Intersect the full-slab result with the hull of these restricted bounds. The centered drift is then added once. The reported tile saving is the sum of the reductions before adding drift.
* Each interval evaluation of a stack link may partition S into up to three intervals before taking the hull of all reduced entries. The well-tied path transistor sees the difference of two uncertain voltages in both drop and gate. The charge model uses the indicated differences exactly. Current evaluation additionally permits independent 2e−12 shifts on those differences. The constant gate on the extra off device ranges separately, with its own current errors. The proof does not require different devices to share one current perturbation.
* If the ordinary right-hand end of the moving window would reach N−2 in a mixed path, the window extends to N. At most 13 path rows and two internal rows are active. When still remote, each internal row uses [−.0012,.0012]. The right message at each of N−2 through N, when remote, is computed from the known unloaded boundary through the remaining remote rows. Every such suffix message is tested against the general rail reserve. Left messages need only satisfy the ordinary reserve. An inverter-only prefix farther to the left falls under the original induction.

## Point certificates and the meaning of spread

F selects exactly +W on every normalized driving gate and −W on every normalized opposing gate. S reverses these selections. The definition includes the parallel on and off groups. In physical voltage this is a common positive shift on every gate of odd stages and a common negative one on every gate of even stages at F. These two vectors belong to the independent full box. For point replay center the gate argument at the exact rational bias (an enclosing interval is used for arithmetic) and set the remaining offset radius to zero. The common DC, domain and remote estimates still cover them.

If the full check gives [L,U], the F check has upper endpoint f and the S check has lower endpoint s with s > f, the spread over all offsets and admitted first passages of the nonempty inclusion is at least s−f. Consequently (U−L)/(s−f) bounds the ratio to that spread from above. It is unnecessary that either witness be globally optimal. This inference requires existence, so only the inclusion is used for the denominator. The numerical span is reported separately.

### Finer point checks

The optional HALF_CELLS build uses the very same functions for the device law, faces and integral. It still constructs all original 1/256 V cells to prove global dominance on the whole domain, including the mixed rows. For path queries, rails, and affine fits it constructs a second grid on demand at 1/512 V with exactly the same domain. Each accessed cell is evaluated once from its endpoints in the checker process. Both first partials and the center enclosures are recomputed. Each finer rectangle is wholly inside one of the original rectangles, so the original global dominance proof covers the queries as well. The finer checker reads the same control format. A certificate's claim is fixed by its header, but a file generated with the finer grid can fail the coarser replay. Run finecheck on the fine files.

The point runs concern the same voltage and offset domain and the same inclusion as the corresponding full-box runs. No smaller current padding, model change or grid-dependent rounding convention defines a different admissible system. The fine subcells only tighten the enclosures used by the proof.
