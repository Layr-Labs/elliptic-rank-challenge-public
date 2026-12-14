# z3iso: 3-isogeny-descent guided search in the Z/3 Tate family

Our own C program (`z3iso_v6.c`) for curves `y^2 + S*x*y + N*y = x^3` with the 3-torsion point (0,0),
`D = S^3 - 27*N`. The 3-isogeny Selmer bound (rules of `z3sel.gp`, published by kaankolcu in submission
8def9ee8) is `omega(N) + k - 1` in the branch `3 !| S, 3 !| N` ("mode 2"), where `k` counts the primes
`p = 1 mod 3` dividing `D`, provided every prime of `N` is a cube modulo every such `p`.

Search direction (idea from the public notes of gunjoh001, submissions 87bb569f, 237bf8bf, dbd347e5, 45340299;
no code or curve reused): pick `s` seed primes of `N`, intersect bit sets of split primes `p` for which every seed
is a cube, choose `k` of them and a multiplier `m` of inert primes, set `D = +-m*prod(p)`, solve
`S^3 = D (mod 81*prod(seeds))` by cube roots and CRT, put `N = (S^3 - D)/27`, and accept when the cofactor of `N`
splits into primes that are cubes modulo every chosen `p`. Each accepted row gets a short Nagao trace score
`S443 = sum_{5<=p<=443, good} (2 - a_p)/(p+1) log p`; rows are sent to PARI `ellrank` in decreasing score.

The 3/10 witness `z3iso-3-10-b26af7d47b86c5.ec` came from

```sh
gcc -O3 -march=native -o z3iso_v6 z3iso_v6.c -lm
Z3MODE=2 ./z3iso_v6 10 2 6 11.385818 0 1 100000 30000 1,2,4,5,8,10,11,16,17,20,22,23,25,29,32
```

(also found by the `S=3,K=6` and `S=4,K=6` splits). Row: `S = 2041`, `N = -45108333825169`,
`D = 4*19*61*103*457*673*8293` (`m = 4`), `N = -37*113*691*1949*8011`, z3 bound `[10, 6, 5]`, `S443 = 33.57`.
Points: `post.gp` (PARI/GP 2.17.4), `setrand(13042026); ellrank(ellminimalmodel(ellinit([S,0,N,0,0])), 0)` gave `[10, 10, 0]`
and the ten points of the witness.

## 3/12 witness `z3iso-3-12-40de137bd53d85.ec`

Same program, same branch (`Z3MODE=2`, `3 !| S`, `3 !| N`), split `S=5` seeds, `K=6` split primes, `C=2` cofactor primes:

```sh
Z3MODE=2 ./z3iso_v6 12 5 6 15.194364 0 1 100000 30000 1,2,4,5,8,10,11,16,17,20,22,23,25,29,32
```

Row: `S = 2802605`, `N = -2232327005264553152 = -2^6*71*107*191*311*1451*53269`,
`D = S^3 - 27N = 11*109*397*691*5197*5413*8893` (`m = 11`, an inert prime), z3sel bound `[12, 6, 7]`, `S443 = 34.02`.
`setrand(13042026); ellrank(ellminimalmodel(ellinit([2802605,0,-2232327005264553152,0,0])), 0)` gave `[12, 12, 0]` and twelve points.
(The program file was updated after the 3/10 run only to enlarge the multiplier array; the search logic is unchanged.)
