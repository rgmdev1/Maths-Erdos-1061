# Erdős Problem 1061

**Research draft by Richard F. Gall.** [Read the manuscript (PDF)](erdos_1061_main.pdf) · [LaTeX source](erdos_1061_main.tex)

Let $S(x)$ count ordered positive integer pairs $(a,b)$ with
$a+b\le x$ and $\sigma(a)+\sigma(b)=\sigma(a+b)$, where
$\sigma(n)$ is the sum of the positive divisors of $n$.
Erdős asked whether $S(x)\sim cx$ for a positive constant $c$.
Eric Li's preprint gives a negative answer and already implies that
the count with gcd exactly 3600 grows faster than $x(\log x)^R$ for
every fixed $R$. See [Li's preprint, Theorems 1.1 and 1.3](https://arxiv.org/abs/2606.25849v1)
and the [Erdős Problems discussion](https://www.erdosproblems.com/forum/thread/1061).

## Results in the draft

Section 2 fixes the denominator in Li's ruling at one and strengthens
the lower bound at gcd 3600 to $x\exp((\log x)^\delta)$ for some fixed
$\delta>0$ and all sufficiently large $x$.

Sections 3 and 4 derive an explicit nonnegative limit for
$S(x)(\log x)^3/x^2$. The limit is positive exactly when some $a,b,a+b$
have the same abundancy index $\sigma(n)/n$.
Section 4 gives an expansion in inverse powers of $\log x$ to every
fixed order. If the leading constant is positive, the rescaled count
approaches it from above.
If no such triple exists, the draft gives the stronger upper bound
$S(x)\ll x^2\exp(-\sqrt{\log x\,\log\log x}/200)$.
A search using the two odd entries after division by the common gcd
excludes every such triple with $a+b\le 10^{15}$. This bounds the
leading constant above by $4.52\times10^{-11}$.

Section 4 also counts the equal-index triples themselves. Their number
up to sum $x$ is $\kappa x+O_\epsilon(x^{3/7+\epsilon})$, where
$\kappa$ is positive exactly when a witness exists.
At every height, a witness is impossible if two of $a/g,b/g,(a+b)/g$
are powers of primes below 1,000, where $g=\gcd(a,b)$.
Independently, any witness with at most four distinct primes across
these three reduced entries must have $a+b>2.5\times10^{62}$.
Such a witness at any height would give a new solution to the
Goormaghtigh equation. Witnesses involving five or more primes
remain possible above the unrestricted $10^{15}$ search bound.

Section 5 gives a sharp count when the prime factors of $a/g$, $b/g$
and $(a+b)/g$ belong to a fixed finite set, where $g=\gcd(a,b)$ can
be arbitrary. For the prime set $\{2,3\}$ the count of ordered pairs
is $(101/324)x+O(1)$.
Section 5 also determines the count when those reduced entries use at
most two distinct primes of any size. It is
$c_2x+O(\log x/\log\log x)$ with $c_2=0.4274760656063457\ldots$.
The coefficient is an explicit sum over primes of the form $2^r\pm1$,
with one extra term from the consecutive prime powers 8 and 9.

Section 6 gives a five-prime family with gcd 3600. Its count is at most
a constant times $x^{3/2}/(\log x)^5$. A matching lower bound for this
family would follow from the multivariate Bateman–Horn conjecture for
four specified linear polynomials and one quadratic polynomial.

The exact order of growth and the existence of an additive triple with
equal abundancy indices remain open in the draft. The manuscript awaits
independent review. [Public problem record](https://www.erdosproblems.com/1061)

## Reproducing the checks

Run the commands from the repository root. The Python checks were tested
with Python 3.12 and SymPy 1.14.0. Install SymPy in a virtual environment
for the algebra and factorization checks.

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install sympy==1.14.0
~~~

These three scripts verify exact identities used in the lower-bound
construction.

~~~sh
python3 checks/check_li_algebra.py
python3 checks/check_fixed_denominator.py
python3 checks/check_zero_forms_symbolic.py
~~~

The equal-abundancy search requires a C++17 compiler. At the full bound
it uses approximately 400 MB for the table of divisor sums.

~~~sh
mkdir -p build
c++ -std=c++17 -O3 checks/search_equal_abundancy.cpp -o build/search_equal_abundancy
build/search_equal_abundancy 100000000
~~~

The expected count is 3,516,621,593 candidate decompositions and zero
equal-abundancy triples.

Section 4 also gives a search by prime exponents. It tests a family with
no upper bound on the common multiplier or the primes in the third entry.
The expected counts are 186,888 friendly pairs, 373,775 complementary
cores, and zero witnesses. It uses SymPy for factorization and verifies
the prime factors used in the search.

~~~sh
python3 checks/search_abundancy_by_factors.py
~~~

An independent height search extends the direct $10^8$ check using the
prime-exponent restriction above. A C++17 sieve produces 29 pairs at
$10^{12}$. Python verifies their indices and checks all 58 ways to
complete them. Allow about 0.5 GB of temporary disk space at this bound.

~~~sh
mkdir -p build
c++ -std=c++17 -O3 checks/search_primitive_pairs.cpp -o build/search_primitive_pairs
python3 checks/search_abundancy_by_factors.py --primitive-pairs build/search_primitive_pairs 1000000000000
~~~

For the $10^{15}$ bound, the Python search handles odd friendly pairs
whose squarefull parts are both at most $10^{11}$, with no limit on
their squarefree factors. The C++ search covers larger squarefull parts
up to the stated height and uses 128-bit integer arithmetic through the
`__uint128_t` extension available in GCC and Clang on 64-bit targets.
Python checks both possible completions of
each pair. The two searches return 2,999 and 42 primitive pairs,
respectively, and zero witnesses.

~~~sh
mkdir -p build
c++ -std=c++17 -O3 checks/search_odd_core_height.cpp -o build/search_odd_core_height
python3 checks/search_odd_abundancy.py --height-search build/search_odd_core_height 1000000000000000
~~~

For reduced entries supported on $\{2,3,5,7\}$, Section 4 excludes
all 63 reduced triples for every common divisor. The check below uses
the Python standard library and the published height bound from the
[von Känel–Matschke tables](https://bmatschke.github.io/solving-classical-diophantine-equations/).

~~~sh
python3 checks/check_four_prime_support.py
~~~

The broader prime-power test uses the Python standard library. It
classifies all 14,028 pairs of distinct primes below 1,000 with no
input bound on any exponent. Only the reduced entries 2 and 5 can
give equal relative indices. Neither 3 nor 7 completes that pair.

~~~sh
python3 checks/check_prime_power_pairs.py
~~~

The four-prime height bound uses a separate exact search for integers
whose digits are all ones in two bases, with at least three digits in
each. Combining the search with published results of Bennett, Garbuz
and Marten leaves only 31 and 8191 through $10^{35}$. The script uses
the Python standard library.

~~~sh
python3 checks/check_repunit_height.py
~~~

## Manuscripts

The two historical notes document earlier approaches. The main draft
contains the current bounds and their proofs.

- Fixed-denominator construction ([PDF](erdos_1061_fixed_denominator.pdf), [LaTeX](erdos_1061_fixed_denominator.tex))
- Growing-dimension upper bound ([PDF](erdos_1061_growing_dimension_upper_bound.pdf), [LaTeX](erdos_1061_growing_dimension_upper_bound.tex))

To rebuild all three PDFs into `build/`, use Tectonic. The checked-in
sources were tested with Tectonic 0.17.0.

~~~sh
mkdir -p build
for source in erdos_1061_*.tex; do
  tectonic -o build "$source" || exit 1
done
~~~
