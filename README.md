# Best constants for products of normalized remainders of the exponential function

By Dylan Ireland, January 2027. Not peer reviewed. Corrections are welcome: please open an issue.

C.-Y. He and F. Qi asked when certain combinations of functions have no negative derivative anywhere on the number line,
and which constants are the best ones in them [1]. The note in this repository, [paper.tex](paper.tex), answers the
question.

The paper is on Hexagon: [hexagon:2701.00406](https://hexagonmath.org/2701.00406).

Correction of January 1, 2027: this answer was not the first one. The user Mingde-Zhang666 of isitsolved.com published the same results on
December 28, 2026, in [a paper with a formal proof](https://isitsolved.com/journal/683c20694007). The note here was written without knowing it.
What remains is an independent proof and the comparison with older work.

## The functions

The exponential function is an infinite sum: e^u = 1 + u + u^2/2 + u^3/6 + ... Cut off the first terms and divide the rest
by its first term. What is left starts with 1 and is called a normalized remainder. The first two are

    T0(u) = (e^u - 1) / u            = 1 + u/2 + u^2/6 + ...
    T1(u) = 2 (e^u - 1 - u) / u^2    = 1 + u/3 + u^2/12 + ...

All of them are positive, grow, grow faster and faster, and so on: no derivative is ever negative. Mathematicians call such a
function absolutely monotonic. A product of two such functions is again one of them. A difference of two products usually
is not. The question is for which differences it is still true.

## An example

Compare T0 times T0 with e^u times T1, and subtract a multiple of the second product from the first one:

    T0(u)^2 - A e^u T1(u)

For A = 1/2 this is (1 - e^u + u e^u) / u^2, and no derivative of it is negative at any u, positive or negative. For every A
larger than 1/2, even A = 0.5001, the difference itself becomes negative when u is large. So 1/2 is the best constant.

## The answer

He and Qi work with a table of functions S(m,n). The column n = 0 has e^u in every place, the next ones have T0, T1 and so on,
and going down one row means taking the derivative. Take four column numbers s1 > t1 >= t2 > s2 >= 0 with s1 + s2 = t1 + t2, and
one row m.

| Difference | No negative derivative exactly if |
| --- | --- |
| S(m,t1) S(m,t2) - A S(m,s1) S(m,s2) | A <= t1! t2! / (s1! s2!) |
| S(m,s1) S(m,s2) - B S(m,t1) S(m,t2) | B <= s1 s2 / (t1 t2) |

The example is the first line with m = 0, s = (2,0) and t = (1,1). The row does not matter. If s2 = 0, the second constant is 0,
so there is no positive B at all. He and Qi had expected one.

Two more kinds of differences in the question have no constant in them. The note proves that they never have a negative
derivative. Three guesses of Qi and of He and Qi are special cases.

## The idea

Each product can be written as a mixture of simple exponential functions e^(ux) with x between 0 and 2, where each x gets a
certain weight. If the weights of a difference are nowhere negative, then no derivative is negative. The main step is to
compare the weights of two products for every single x. That the constants cannot be larger is seen far to the right and far
to the left on the number line, where the functions have simple approximations.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages. It takes about a minute and a half. The last line has to be CONFIRMED. The
program calculates with fractions, so there are no rounding errors. It checks the weights of the products, compares them at 399
points in 350 cases, and shows in a few cases that a constant that is one percent too large fails.

    python3 second_check.py

This takes a few seconds. It shares no code with the first program. It calculates with 400 digits and tests the signs of the
derivatives of order 0 to 8 at six points for all four kinds of differences, and the failure of constants that are too
large.

The programs only cover small cases. That the statements hold in general rests on the proofs, which do not use them.

## Earlier work

- C.-Y. He and F. Qi [1] introduced the table of functions, found an integral for each of them, proved that the smallest cases are
  positive, and asked the question. It is repeated in a survey by F. Qi [2]. Two of the guesses are older [3, 4].
- The functions are special cases of Kummer's confluent hypergeometric function. In that language parts of the answer were known.
  S. I. Kalmykov and D. B. Karp [5, 6] have results that contain, for u > 0, the first line of the table with the constant given
  there, and one of the two kinds without a constant. M. E. H. Ismail and A. Laforgia [7] and A. Baricz and M. E. H. Ismail [8]
  have the cases in which the two inner numbers are equal and the outer ones differ from them by 1, for the second line and for
  the same kind without a constant. The formulas in [8] work for negative u too.
- The note says in detail what is taken from where. We did not find the rest in the literature, but it may exist in another
  notation.

How the work was made is stated in the Acknowledgments of the note.

1. C.-Y. He and F. Qi, [Integral representations for specific Maclaurin series and their applications to normalized remainder of
   exponential function](https://doi.org/10.30538/oms2026.0287), *Open Journal of Mathematical Sciences* 10 (2026), 296-305.
2. F. Qi, [Theory of normalized remainders in Taylor series expansions](https://arxiv.org/abs/2512.15797), preprint, 2026.
3. F. Qi, [Absolute monotonicity of normalized tail of power series expansion of exponential
   function](https://doi.org/10.3390/math12182859), *Mathematics* 12 (2024), 2859.
4. T. Zhang and F. Qi, [Decreasing ratio between two normalized remainders of Maclaurin series expansion of exponential
   function](https://doi.org/10.3934/math.2025663), *AIMS Mathematics* 10 (2025), 14739-14756.
5. S. I. Kalmykov and D. B. Karp, [Log-concavity for series in reciprocal gamma functions and
   applications](https://arxiv.org/abs/1206.4814), *Integral Transforms and Special Functions* 24 (2013), 859-872.
6. S. I. Kalmykov and D. B. Karp, [Log-convexity and log-concavity for series in gamma ratios and
   applications](https://arxiv.org/abs/1211.2882), *Journal of Mathematical Analysis and Applications* 406 (2013), 400-418.
7. M. E. H. Ismail and A. Laforgia, [Monotonicity properties of determinants of special
   functions](https://doi.org/10.1007/s00365-005-0627-4), *Constructive Approximation* 26 (2007), 1-9.
8. A. Baricz and M. E. H. Ismail, [Turan type inequalities for Tricomi confluent hypergeometric
   functions](https://arxiv.org/abs/1110.4699), *Constructive Approximation* 37 (2013), 195-221.

The note has the full list of references.

## License and citation

Programs: MIT License. Note and text: CC BY 4.0. See [LICENSE](LICENSE) and [LICENSE-TEXT.md](LICENSE-TEXT.md). To cite
this work, use [CITATION.cff](CITATION.cff) or the "Cite this repository" button on GitHub.
