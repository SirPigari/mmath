# M-Math

Math engine for a calculator im working on.
Supports all numbers in set [M](#definition-of-set-m)  
(M stands for nothing yet)

## Definition of set M

```math
\begin{aligned}
M &=
\left\{
\left(\frac{a}{b}+\frac{c}{d}i\right)^{\frac{n}{m}}
\cdot 10^q
\;\middle|\;
\begin{gathered}
a,b,c,d,n,m,q\in\mathbb{Z}_{128},\\
b,d,m\neq 0
\end{gathered}
\right\}
\\[12pt]
\mathbb{Z}_{128}
&=
\left\{
x\in\mathbb{Z}
\;\middle|\;
-2^{127}\leq x<2^{127}
\right\}
\end{aligned}
```

## References

- [Gaussian Rationals](https://en.wikipedia.org/wiki/Gaussian_rational)
- [Complex log](https://en.wikipedia.org/wiki/Complex_logarithm)
- [Eulers formula](https://en.wikipedia.org/wiki/Euler%27s_formula)

## License

[MIT](./LICENSE)
