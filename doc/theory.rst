Theory of the correction
************************

The correction matrix
=====================

The measured peak areas are a linear combination of the contributions
from the different tracer isotopologues. Let :math:`x_j` denote the
amount of a tracer isotopologue and :math:`A_{ij}` the expected
signal in measurement :math:`i` per unit of that isotopologue.
For comparable signals,

.. math::

   y_i = \sum_j A_{ij}x_j.

The collection of coefficients :math:`A_{ij}` is the correction
matrix. The natural isotopic abundances, tracer purities, ion formulas,
acquisition channels and resolution determine these coefficients.
For a single-tracer MS experiment with complete nominal measurements,
the columns correspond to the intended tracer counts. MS/MS and
multiple labeling experiments can require more columns.

For example, consider one carbon atom, a natural abundance of ¹³C
of 0.0107 and ¹³C tracer purity of 0.99. If the natural abundance of
the tracer element is corrected, the low-resolution correction matrix
is

.. math::

   A = \begin{pmatrix}0.9893 & 0.01 \\ 0.0107 & 0.99\end{pmatrix}.

The first column describes an unlabeled site, the second a site
originating from the tracer. More complex isotope clusters are
constructed by combining the distributions of individual atoms.

Enumeration of label states
===========================

For intact MS, the label state is specified by the number of tracer
atoms of each element. For MS/MS, the measurement depends on the
membership of atoms in fragments. Partition the accessible sites of
each tracer element into disjoint sets according to the fragments
in which they are retained. For a set :math:`b` containing
:math:`n_b` atoms, the state records a tracer count :math:`s_b`
between 0 and :math:`n_b`. There are
:math:`\prod_b(n_b+1)` model states.

For example, with three carbons, a fragment retaining C1 and C2
requires two counts (retained and lost) and six states. Adding
a fragment containing C2 and C3 separates all three positions,
giving eight possible states. Atoms with the same fragment membership
are indistinguishable in this model. Their count can be used without
assuming that labels are randomly distributed over different positions.

Calculation of isotope probabilities
======================================

For each element :math:`e`, let :math:`P_e` denote the isotope
probability polynomial of a tracer atom, :math:`B_e` that of
an unlabelled accessible atom, and :math:`N_e` the natural isotope
polynomial. A term of a polynomial is :math:`p_i u^{d_i}v^{k_i}`,
where :math:`p_i` is the isotope probability, :math:`d_i` its
mass shift in integer nanodaltons and :math:`k_i` its nominal shift,
both relative to the lightest isotope in the database.

For a moiety containing :math:`a_e` accessible sites, :math:`h_e`
of which originate from the tracer, and :math:`b_e` additional
non-labelable atoms, its isotope cluster is calculated as

.. math::

   \prod_e P_e^{h_e} B_e^{a_e-h_e} N_e^{b_e}.

The product corresponds to convolution of the isotope distributions.
For nominal acquisition only the nominal shifts are retained. For
exact-mass acquisition both the nominal and exact shifts are retained.
Small probabilities are not discarded by an arbitrary threshold, including
for large molecules and high-resolution single-tracer MS. Contributions may
be smaller than floating-point precision, but no probability-based
truncation is used by default.

Efficient matrix construction
-----------------------------

One mathematical model is used for all acquisitions, but the
calculation is adapted to the measured channels. For nominal mass
data the coefficients of the probability polynomials are evaluated
by array convolution. Isotope distributions are reused for all
states with the same number of retained and lost tracer atoms.
For exact-mass acquisitions isotope distributions are first built
by elemental blocks, including the fixed background of non-tracer
and derivative atoms. Two-isotope blocks also use convolution.
Large fine-structure clusters can remain factored into smaller
distributions: their probabilities are summed within the mass
windows without constructing the complete combination of masses.
The range sums combine nonnegative contributions, including very
small peaks, rather than subtracting nearly equal cumulative
probabilities. Arbitrary measured transmission profiles are
evaluated over their physical support.

For single-tracer MS with the conventional series of tracer-shifted
mass fractions, the resolution limit is calculated at the monoisotopic
ion as usual. The background mass distribution is integrated directly
over these windows using the isotope masses in the database, without
rounding them to nanodaltons. For a tracer element with two isotopes,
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
nonzero signal for at least one population; it does not depend on
the sample's actual labeling distribution. For the editor's test
areas, the 50% independent incorporation example is computed from
the average of the two isotope distributions at each accessible
site. This is mathematically equivalent to predicting the areas
from the independent binomial distribution of tracer counts.

MS/MS
=====

Let :math:`P_j(r)` and :math:`L_j(l)` denote the isotope
probabilities for the product ion and the complementary loss,
conditional on label state :math:`j`. These moieties contain disjoint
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
measurements contribute to the fit; missing channels and multiple
or overlapping observations change column sums.

.. _inverse:

Estimation of the isotopologue distributions
=============================================

For a single calibrated group, IsoCor minimizes the squared area
residuals subject to nonnegative intensities. Corrected fractions
are obtained by dividing the fitted intensities by their total.
For individual quantities, absolute intensity is reported only
when the calibrated operator determines that intensity.

For well-conditioned, full-column-rank correction matrices, IsoCor can
first calculate the unconstrained least-squares solution. If every
component is strictly positive and the solution satisfies the numerical
optimality checks, it is also the solution of the nonnegative
least-squares problem. The factorization can be reused for another
sample with the same correction matrix. For ill-conditioned, singular
or underdetermined matrices and for solutions on or close to a
nonnegativity constraint, IsoCor uses its constrained solver instead.
This changes how the numerical problem is solved, not the correction
model or objective. The calculation does not clip negative fractions
to accept a direct solution.

When groups have unknown separate scales, their measured peak
proportions constrain a common composition. Let :math:`x` now
represent nonnegative fractions summing to one, and let
:math:`p_g` denote the observed within-group proportions.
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
status "within spectrum only". A precursor class is reported only if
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
same molecule, each has its own correction operator, constructed
from its ion formula, fragment map, resolution and acquisition
channels. The columns of all operators describe the same label
states, partitioned by atom membership across all the measured
fragments. The equations above are then stacked for every group
in every file. An independent scaling factor cancels within each
group. This allows complementary constraints to determine fractions
that neither acquisition determines separately (see :ref:`joint_scales`).

For the fitted proportions, stack the group equations and the
normalization constraint in a matrix :math:`H`. A linear quantity
:math:`c^Tx` is invariant along null-space directions if
:math:`c` lies in the row space of :math:`H`. IsoCor uses a singular
value decomposition with relative rank threshold 10⁻¹⁰ and
a projection tolerance of 10⁻⁸ times max(1, norm of c).
Optional bounds arise from linear optimization over the closure
of the compatible nonnegative compositions. Identical objectives on
the same fitted constraints need only be optimized once. If a
nonnegative quantity is exactly zero in a known feasible composition,
its lower bound is zero, without numerical optimization. All other
requested bounds are calculated by linear programming with the same
constraints and numerical fallback rules. A feasible range is specific
to the fitted sample and is never reused for a different composition.

The row space of the absolute response matrix, isotope-count weight
vectors, and isotopic identifiers can be reused between samples with
identical relevant settings and state ordering. In contrast, the
constraints derived from fitted proportions, their row space, and the
conditional fractions are calculated for each sample.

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
Joint correction additionally assumes a common tracer-origin
population and consistent tracer atom counts and numbering across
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
separately. Do not combine incompatible populations merely to reduce
the number of calculations.

References
==========

For resolution-dependent isotope correction of MS data, see
Millard et al. (2019), Bioinformatics, 35, 4484–4487,
https://doi.org/10.1093/bioinformatics/btz209.

For background on natural abundance and isotope purity corrections
in tandem MS, see Heinrich et al. (2018), Scientific Reports,
https://doi.org/10.1038/s41598-018-36293-4.
