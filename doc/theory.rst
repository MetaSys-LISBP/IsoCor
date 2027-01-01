Theory of the correction
************************

The correction matrix
=====================

Isotope correction relates the measured mass fractions (or MS/MS
transition areas) to the underlying distribution of tracer-derived
atoms. Let :math:`x_j` denote the fraction of molecules in labeling
state :math:`j` (the fractions sum to one) and :math:`A_{ij}` the
expected signal in measurement :math:`i` per unit of that state.
For comparable peak areas :math:`y_i`,

.. math::

   y_i = s \sum_j A_{ij}x_j,

where :math:`s` is an unknown intensity scale. The matrix :math:`A`
is the correction matrix. Its coefficients depend on natural isotope
abundances, tracer purities, ion formulas, precursor and product
selection and mass resolution. In MS, the columns correspond to
tracer isotopologues defined by the counts of all tracers. In MS/MS,
additional columns can describe which atoms are retained by fragments.
See :doc:`definitions` for the difference between measured mass
fractions and corrected tracer isotopologues.

For example, consider one carbon atom, a natural abundance of ¹³C
of 0.0107 and ¹³C tracer purity of 0.99. If the natural abundance of
the tracer element is corrected, the low-resolution correction matrix
is

.. math::

   A = \begin{pmatrix}0.9893 & 0.01 \\ 0.0107 & 0.99\end{pmatrix}.

The first column describes an unlabeled site, the second a site
originating from the tracer. More complex isotopic clusters are
constructed by combining the distributions of individual atoms.

Labeling states
===============

For MS, a labeling state specifies the number of atoms derived from
each tracer. For MS/MS, the signals also depend on which atoms are
retained by the product ions. We group the labelable atoms of each
tracer element according to the set of fragments retaining them. For a set :math:`b` containing
:math:`n_b` atoms, the state records a tracer count :math:`s_b`
between 0 and :math:`n_b`. There are
:math:`\prod_b(n_b+1)` labeling states.

For example, with three carbons, a fragment retaining C1 and C2
requires two counts (retained and lost) and six states. Adding
a fragment containing C2 and C3 separates all three positions,
giving eight possible states. Atoms retained by the same set of fragments are indistinguishable in
these measurements. Their tracer count can be used without assuming
random labeling of different positions. Summing the fractions of
states with the same total counts for each tracer yields the precursor
tracer isotopologue fractions.

Calculation of isotope probabilities
======================================

For each element :math:`e`, let :math:`P_e` denote the isotope
probability polynomial of a tracer atom, :math:`B_e` that of
an unlabelled accessible atom, and :math:`N_e` the natural isotope
polynomial. A term of a polynomial is :math:`p_i u^{d_i}v^{k_i}`,
where :math:`p_i` is the isotope probability, :math:`d_i` its
exact mass shift and :math:`k_i` its nominal shift,
both relative to the lightest isotope in the database.

For a moiety containing :math:`a_e` accessible sites, :math:`h_e`
of which originate from the tracer, and :math:`b_e` additional
non-labelable atoms, its isotopic cluster is calculated as

.. math::

   \prod_e P_e^{h_e} B_e^{a_e-h_e} N_e^{b_e}.

The product corresponds to convolution of the isotope distributions.
For nominal acquisition the nominal isotope shifts are added, rather
than rounding the total exact mass shift. For exact-mass acquisitions,
both shifts are retained. Exact mass shifts are calculated on an integer
grid derived from the isotope masses, preserving the precision of the
isotope database in all correctors. Measured m/z and instrumental settings
are represented by floating-point numbers. No probability cutoff is
applied by default, including for large molecules. Numerical precision
and computational size limits still apply.

Efficient matrix construction
-----------------------------

One mathematical model is used for all acquisitions, but the
calculation is adapted to the measured channels. For nominal mass
data the coefficients of the probability polynomials are evaluated
by array convolution. Reusing the powers of elemental isotope
distributions avoids repeating the same convolutions. Isotope
distributions of non-tracer and derivative atoms are reused, as are
distributions for states with the same number of retained and lost tracer atoms.
For exact-mass acquisitions isotope distributions are first built
by elemental blocks, including the fixed background of non-tracer
and derivative atoms. Two-isotope blocks also use convolution.
Large fine-structure clusters can remain factored into smaller
distributions: their probabilities are summed within the mass
windows without constructing the complete combination of masses.
The resulting correction accounts for even very small probabilities.
Measured transmission profiles can also be used.

For single-tracer MS with the conventional series of tracer-shifted
mass fractions, the resolution limit is calculated at the monoisotopic
ion as usual. The background mass distribution is integrated directly
over these windows using the isotope masses at their database precision.
For a tracer element with two isotopes,
convolution with the tracer purity and, when requested, its natural
abundance then gives the correction matrix. For tracer elements with
more than two isotopes, exact-mass blocks for the tracer and background
are integrated together for each column of the matrix. The same
block and window-summation operations are used for the other acquisition
types. If the isotope distribution exceeds the computational size
limit, IsoCor reports an error rather than discarding small probabilities.

For two nominal channels, selection simplifies the general MS/MS
expression below. If the measured precursor has shift :math:`k` and
the product has shift :math:`i`, the complementary loss must have
shift :math:`k-i`. Hence the coefficient for state :math:`j` is

.. math::

   A_{(k,i),j}=c_{(k,i)} P_j(i)L_j(k-i).

Here the calibrated factor is that of the corresponding transition.
A missing or impossible isotope shift has probability zero.
With full precursor transmission no loss calculation is required.

Identical correction matrices are reused in a batch if the ion
definition, tracer properties and all physical measured channels,
including resolution and response factors, are identical. A change
in measured peak area alone does not change the correction matrix.
This is automatic and applies to the graphical, command-line
and Python interfaces.

Generation of the theoretical measurement list is also independent
of a complete correction matrix. For each accessible tracer site,
the union of possible isotope identities with and without tracer
incorporation is considered. This gives the channels that can have
nonzero signal for at least one labeling distribution. It does not
depend on the sample's actual labeling distribution. For the editor's test
areas, the 50% independent incorporation example is computed from
the average of the two isotope distributions at each accessible
site. This is mathematically equivalent to predicting the areas
from the independent binomial distribution of tracer counts.

MS/MS
=====

Let :math:`P_j(r)` and :math:`L_j(l)` denote the isotope
probabilities for the product ion and the complementary loss,
conditional on labeling state :math:`j`. These moieties contain disjoint
atoms. The precursor mass shift is the sum of the mass shifts of
the product and loss. Let :math:`D_i(r)` be the response of the
product channel and :math:`Q_i(r+l)` the precursor transmission.
Then

.. math::

   A_{ij} = c_i \sum_r P_j(r)D_i(r) \sum_l L_j(l)Q_i(r+l),

where :math:`c_i` is the calibrated response factor for that
measurement. For full precursor transmission :math:`Q_i=1`,
so the inner sum is one. For nominal selection of M+2 to M+1,
only a product shift of +1 and complementary shift of +1
contribute to that row. For exact-mass selection the shifts are
added in mass units, then divided by the respective absolute ion
charge for conversion to m/z. This handles precursor and product
ions with different charges.

The response of a channel may be nominal, an explicit m/z interval,
or a region defined by the resolution criterion (see :doc:`settings`).
The direct GeneralizedMetaboliteCorrector Python interface also accepts measured transmission curves.
The matrix is not renormalized column by column. Only the specified
measurements contribute to the fit, so missing or overlapping
measurements may change column sums.

.. _worked_msms_matrix:

Example: correction matrix for high-resolution MS/MS with two tracers
---------------------------------------------------------------------

Consider a hypothetical precursor C2N, with atoms C1, C2 and N1,
labeled with ¹³C and ¹⁵N. The product CN retains C1 and N1 and loses
C2. All eight possible resolved transitions are measured with comparable
peak areas (one intensity scale). Both ions have charge +1 and a
constant resolving power of 100 000. Tracer purities are 0.99 for ¹³C
and 0.995 for ¹⁵N, and the natural abundance of both tracer elements
is corrected (0.0107 for ¹³C and 0.00364 for ¹⁵N).

The columns of the correction matrix correspond to eight labeling
states, written as three digits in the order (C1, C2, N1). A digit 1
means an atom originates from the tracer. In a row, the digits instead
indicate the actual heavy-isotope identities measured by MS/MS.
For instance, 010 and 100 have the same exact precursor mass, but
different product masses. The table shows the corresponding transitions
and normalized peak areas :math:`y` for the specified
labeling state fractions :math:`x=(1,2,3,4,5,6,7,8)/36`.

.. list-table:: Measured channels and theoretical fractions
   :header-rows: 1

   * - State
     - Precursor (¹³C, ¹⁵N)
     - Product (¹³C, ¹⁵N)
     - Precursor m/z
     - Product m/z
     - x
     - y
   * - 000
     - (0, 0)
     - (0, 0)
     - 38.002525
     - 26.002525
     - 0.027778
     - 0.029583
   * - 001
     - (0, 1)
     - (0, 1)
     - 38.999560
     - 26.999560
     - 0.055556
     - 0.056965
   * - 010
     - (1, 0)
     - (0, 0)
     - 39.005880
     - 26.002525
     - 0.083333
     - 0.084104
   * - 011
     - (1, 1)
     - (0, 1)
     - 40.002915
     - 26.999560
     - 0.111111
     - 0.111376
   * - 100
     - (1, 0)
     - (1, 0)
     - 39.005880
     - 27.005880
     - 0.138889
     - 0.138584
   * - 101
     - (1, 1)
     - (1, 1)
     - 40.002915
     - 28.002915
     - 0.166667
     - 0.165708
   * - 110
     - (2, 0)
     - (1, 0)
     - 40.009235
     - 27.005880
     - 0.194444
     - 0.193334
   * - 111
     - (2, 1)
     - (1, 1)
     - 41.006270
     - 28.002915
     - 0.222222
     - 0.220347

Each atom contributes a light or heavy isotope with probabilities
given by its origin. The atomic matrices, with non-tracer origin
and tracer origin as columns, are

.. math::

   B_C=\begin{pmatrix}0.9893&0.01\\0.0107&0.99\end{pmatrix},
   \qquad B_N=\begin{pmatrix}0.99636&0.005\\0.00364&0.995\end{pmatrix}.

The probability of observing a particular transition from a given
labeling state is the product of the probabilities for its atoms.
For example, the entry in row 000 and column 100 is
0.01 × 0.9893 × 0.99636 = 0.00985698948. This is the probability
that all three atoms are light, even though C1 originates from the
tracer. The full correction matrix is the Kronecker product
:math:`A=B_C\otimes B_C\otimes B_N`.

.. list-table:: Correction matrix (rounded for display)
   :header-rows: 1
   :stub-columns: 1

   * - Row / column
     - 000
     - 001
     - 010
     - 011
     - 100
     - 101
     - 110
     - 111
   * - 000
     - 0.9752
     - 0.0049
     - 0.0099
     - 4.95e-05
     - 0.0099
     - 4.95e-05
     - 9.96e-05
     - 5.00e-07
   * - 001
     - 0.0036
     - 0.9738
     - 3.60e-05
     - 0.0098
     - 3.60e-05
     - 0.0098
     - 3.64e-07
     - 9.95e-05
   * - 010
     - 0.0105
     - 5.29e-05
     - 0.9758
     - 0.0049
     - 0.0001
     - 5.35e-07
     - 0.0099
     - 4.95e-05
   * - 011
     - 3.85e-05
     - 0.0105
     - 0.0036
     - 0.9745
     - 3.89e-07
     - 0.0001
     - 3.60e-05
     - 0.0099
   * - 100
     - 0.0105
     - 5.29e-05
     - 0.0001
     - 5.35e-07
     - 0.9758
     - 0.0049
     - 0.0099
     - 4.95e-05
   * - 101
     - 3.85e-05
     - 0.0105
     - 3.89e-07
     - 0.0001
     - 0.0036
     - 0.9745
     - 3.60e-05
     - 0.0099
   * - 110
     - 0.0001
     - 5.72e-07
     - 0.0106
     - 5.30e-05
     - 0.0106
     - 5.30e-05
     - 0.9765
     - 0.0049
   * - 111
     - 4.17e-07
     - 0.0001
     - 3.86e-05
     - 0.0105
     - 3.86e-05
     - 0.0105
     - 0.0036
     - 0.9752

The measured proportions satisfy :math:`y=Ax`. All eight
labeling state fractions can be recovered in this example. The
joint precursor tracer isotopologue fractions are sums of the fractions of states
with the same number of ¹³C and ¹⁵N tracer-derived atoms. For example,
the precursor tracer isotopologue with one tracer-derived carbon and
no tracer-derived nitrogen combines states
010 and 100, giving :math:`(3+5)/36=0.222222\ldots`.
In order (0,0), (0,1), (1,0), (1,1), (2,0), (2,1), the recovered
fractions are [0.027778, 0.055556, 0.222222, 0.277778, 0.194444,
0.222222].

Without precursor selection, only four product peaks are measured.
The correction matrix is obtained by adding rows with the same CN
product isotope composition (000 + 010, 001 + 011, 100 + 110,
101 + 111). Two states differing only in the labeling of the lost
C2 make identical contributions. None of the six joint precursor
isotopologue fractions can be quantified uniquely for this population,
but the ¹⁵N enrichment of the precursor is still identifiable
(0.555556), because all nitrogen is retained in CN. The unlabeled
precursor fraction, for example, can range from 0 to 0.111111.
See :doc:`identifiability` for an explanation of these ranges.

**How to reproduce this example in IsoCor.** The example archive
contains the exact areas (scaled to a total of 100 000), Method.dat and
Settings.json for both cases:

* ``MSMS_selected_precursors/Multiple_13C_15N_high_Q1_high_product``
  (eight transitions, selected precursors).
* ``MSMS_all_precursors/Multiple_13C_15N_high_resolution``
  (four product peaks, all precursors transmitted).

Load each example's Measurements.tsv and Settings.json in the main
correction window as described in :doc:`tutorials`.
In the Correction method editor, you can also load the example
Method.dat, select X and **MS/MS · selected precursors**, set both
**Precursor (Q1)** and **Product** to **High**, **Constant**, 100000,
and select both tracers with the purities above and correction of their
natural abundances enabled. Click **Generate m/z list**, enter the areas
from Measurements.tsv (match by precursor and product m/z, not row
order), then click **Test correction**. For the other acquisition
use the corresponding method and settings and select
**MS/MS · all precursors**. Inspect the **Fraction ranges**.

The Python interface can construct the matrix directly.
Its column order is given by ``corrector.states`` and
``corrector.blocks`` (see :doc:`library_doc`).

.. _inverse:

Calculation of isotopologue distributions
=========================================

For a single group of comparable peak areas, IsoCor estimates
:math:`s x` by minimizing the squared area residuals with nonnegative
intensities. Normalization of these fitted intensities gives
:math:`x`, from which the tracer isotopologue fractions are calculated.
For individual quantities, absolute intensity is reported only
when the calibrated operator determines that intensity.

For well-conditioned, full-column-rank correction matrices, IsoCor can
first calculate the unconstrained least-squares solution. If every
component is strictly positive and the solution satisfies the numerical
optimality checks, it is also the solution of the nonnegative
least-squares problem. The factorization can be reused for another
sample with the same correction matrix. For ill-conditioned, singular
or underdetermined matrices and for solutions on or close to a
nonnegativity constraint, IsoCor uses nonnegative least squares instead.
Peak areas are scaled before optimization to make the correction
independent of signal units. A bounded least-squares solver is used
when needed for numerical stability. This changes how the numerical
problem is solved, not the correction model or objective. The calculation does not clip negative fractions
to accept a direct solution.

When groups have unknown separate scales, their measured peak
proportions constrain the same labeling distribution. Let
:math:`p_g=y_g/(\mathbf{1}^{T}y_g)` denote the measured within-group
proportions.
The exact constraint is

.. math::

   (A_g-p_g\mathbf{1}^{T}A_g)x=0,\qquad \mathbf{1}^{T}x=1.

Group coefficients are scaled by a common factor to avoid numerical
dependence on arbitrary signal units. IsoCor minimizes, with equal
group weights,

.. math::

   \sum_g \left\lVert \frac{A_g x}{\mathbf{1}^{T}A_g x}-p_g \right\rVert^2,
   \qquad x \ge 0,\quad \mathbf{1}^{T}x=1.

A damped Gauss-Newton iteration solves each linearized step by
non-negative least squares. The problem is not convex, so the search
starts from the solution of the linear equations above and from
several other compositions, and the best minimum is kept.

A spectrum whose proportions are the same for every composition, for
instance one with a single channel, carries no information on the
composition and is not used to optimize it. Its measured proportions
and the presence of a predicted signal are nevertheless checked. If the numerical search does not obtain a compatible stationary fit,
for instance when a spectrum loses its predicted signal, an affected
spectrum can be excluded and the remaining spectra fitted again.
This is a numerical fallback, not proof that the excluded measurements
are incorrect. Such a result is explicitly marked as a partial correction.

An excluded spectrum is next fitted alone. Its areas cannot say how
abundant the molecules it observes are, but they can give the
distribution within them. If the spectrum is reproduced to within 1%,
the conditional fractions that it determines are reported with the
status "within spectrum only". A conditional quantity for a precursor is reported only if
every composition reproducing the spectrum contains it. Otherwise the
spectrum is set aside. Both situations are reported in the messages
and the quality control report: check the peak areas, since the
excluded spectrum is not necessarily the wrong one.

A multi-spectrum fit is labelled exact only when all measured spectra
are accounted for and every predicted proportion is within 10⁻⁷ of
the measured one. A positive measured spectrum cannot be reproduced
by zero predicted signal. Otherwise the fit is approximate or partial,
and it is rejected if conditional_fit is exact. Inspect the residuals and
validate the data and model.

When independent files contain complementary measurements of the
same molecule, each has its own correction matrix, constructed
from its ion formula, fragment map, resolution and acquisition
channels. The columns of all matrices describe the same labeling states,
accounting for the atoms retained by all measured fragments. The
equations above are then combined for every group in every file. An independent scaling factor cancels within each
group. This allows complementary constraints to determine fractions
that neither acquisition determines separately (see :ref:`joint_scales`).

For the fitted proportions, stack the group equations and the
normalization constraint in a matrix :math:`H`. A linear quantity
:math:`c^Tx` is invariant along null-space directions if
:math:`c` lies in the row space of :math:`H`. IsoCor evaluates this condition
numerically. For quantities that cannot be uniquely determined,
linear programming can calculate the minimum and maximum compatible
values subject to nonnegativity and the fitted constraints. Numerical
feasibility checks are used to verify the computed limits. If the
constraints must be relaxed or a conservative limit reported, this is
indicated in the results. These ranges describe information accessible from the measurements, not
experimental confidence intervals. See :doc:`identifiability`.

For a conditional fraction :math:`r=(a^Tx)/(b^Tx)`, invariance of
the ratio is certified when :math:`a-rb` lies in the row space,
wherever the denominator is positive. This condition permits
determination of some conditional quantities even if the total
precursor abundance is not identified.

Assumptions and limits
======================

The model assumes known ion composition and deterministic atom
retention, independent isotope draws conditional on tracer status,
and known relative response factors within calibrated groups.
Joint correction additionally assumes the same labeling distribution
and consistent tracer atom counts and numbering across
the participating methods (:ref:`joint_consistency`).
The distribution of intended tracer labels over positions may be
correlated. The purity model assumes independence of impurity at
individual labeled sites. Chemical exchange, isotope-dependent
fragmentation yields or multiple unknown fragment atom maps require
additional information that is not inferred by IsoCor.

Corrections use dense matrices. The default limits are 5,000 states,
200,000 entries per materialized isotope block or product-window
cluster, and 5 million matrix entries. A fine-structure cluster may
have more combinations than this block limit if it can be evaluated
without constructing the full cluster. A theoretical measurement
list can also contain more candidate transitions than can be
corrected together in one dense matrix. Large joint models, fitting,
identifiability and fraction bounds can remain computationally
expensive, especially with several overlapping fragment maps.
The state and peak limits can be explicitly adjusted in the Python
API, but the dense correction matrix limit remains. Where the
analytical data allow it, model independent ions or fragment subsets
separately. Do not combine measurements of different labeling distributions
merely to reduce the number of calculations.

References
==========

For resolution-dependent isotope correction of MS data, see
Millard et al. (2019), Bioinformatics, 35, 4484–4487,
https://doi.org/10.1093/bioinformatics/btz209.

For background on natural abundance and isotope purity corrections
in tandem MS, see Heinrich et al. (2018), Scientific Reports,
https://doi.org/10.1038/s41598-018-36293-4.
