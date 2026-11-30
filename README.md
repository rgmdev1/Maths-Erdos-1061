# Erdős Problem 1061

Let $S(x)$ count ordered positive integer pairs $(a,b)$ with
$a+b\le x$ and $\sigma(a)+\sigma(b)=\sigma(a+b)$, where
$\sigma(n)$ is the sum of the positive divisors of $n$.
Erdős asked whether $S(x)\sim cx$ for a positive constant $c$.

The [main research draft](erdos_1061_main.pdf) develops a
fixed-gcd version of [Eric Li's proposed disproof](https://arxiv.org/abs/2606.25849).
It derives $S(x)\ge x\exp((\log x)^\delta)$ for some fixed
$\delta>0$ and all sufficiently large $x$, even counting only pairs
with greatest common divisor 3600.
It also gives an argument that $S(x)(\log x)^3/x^2$ tends to an
explicit nonnegative constant. The constant is positive exactly when
some $a,b,a+b$ have the same abundancy index $\sigma(n)/n$.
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
The exact order of growth remains unresolved, and the manuscript awaits
independent review. See the [public problem record](https://www.erdosproblems.com/1061).

Section 6 gives a five-prime family with gcd 3600. Its count is at most
a constant times $x^{3/2}/(\log x)^5$. A matching lower bound for this
family would follow from the multivariate Bateman–Horn conjecture for
four specified linear polynomials and one quadratic polynomial. The
simultaneous-prime lower bound remains conjectural.

Section 5 gives a sharp count when the prime factors of $a/g$, $b/g$
and $(a+b)/g$ belong to a fixed finite set, where $g=\gcd(a,b)$ can
be arbitrary. For the prime set $\{2,3\}$ the count of ordered pairs
is $(101/324)x+O(1)$.
Section 5 also determines the count when those reduced entries use at
most two distinct primes of any size. It is
$c_2x+O(\log x/\log\log x)$ with $c_2=0.4274760656063457\ldots$.
The coefficient is an explicit sum over primes of the form $2^r\pm1$,
with one extra term from the consecutive prime powers 8 and 9.

The [fixed-denominator note](erdos_1061_fixed_denominator.pdf) and
[earlier upper-bound note](erdos_1061_growing_dimension_upper_bound.pdf)
give background. Each PDF has a corresponding TeX source.

## Reproducing the checks

These three Python scripts use SymPy to check the algebra in the lower-bound
construction. Run them from the repository root with SymPy installed.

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
up to the stated height. Python checks both possible completions of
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

To rebuild the main PDF in the build directory, run the following
command with Tectonic installed.

~~~sh
mkdir -p build
tectonic -o build erdos_1061_main.tex
~~~
