\\ s1v_rank.gp -- rank stage for the candidates of s1v (own code, PARI/GP 2.17.4)
\\ env: S1V_IN (candidate file), S1V_OUT (directory for .ec files), S1V_MINR (write curves with lower bound >= this), S1V_EFF (ellrank effort)
\\ input line:  m w x_i x_j S300 S1000 S2000 S5000 Hint      E: y^2 = x (x - m^2)(x + w)
\\ output line: m w S5000 H(E) H(E') lb ub npts seconds
default(parisize, 100000000); default(parisizemax, 4000000000);
fin = getenv("S1V_IN"); outd = if(getenv("S1V_OUT"), getenv("S1V_OUT"), "found");
modeA = getenv("S1V_MODE") == "A";
minr = if(getenv("S1V_MINR"), eval(getenv("S1V_MINR")), 99);
eff = if(getenv("S1V_EFF"), eval(getenv("S1V_EFF")), 1);
tmax = if(getenv("S1V_TMAX"), eval(getenv("S1V_TMAX")), 300);
H(E) = log(max(abs(E.c4)^3, E.c6^2)) / 12.;
cstr(x) = if(denominator(x) == 1, Str(numerator(x)), Str(numerator(x), "/", denominator(x)));
writeec(fn, E, pts, tag) = {
  write(fn, "# ", tag);
  write(fn, "E ", strjoin(apply(s -> Str(s), E[1..5]), " "));
  for (k = 1, #pts, write(fn, "P ", cstr(pts[k][1]), " ", cstr(pts[k][2])));
  write(fn, "#CLAIM rank=", #pts);
}
\\ keep a maximal independent subset (greedy on the height-matrix determinant), points of infinite order only
indep(E, pts) = {
  my(r = []);
  for (k = 1, #pts, my(P = pts[k]); if (P == [0] || ellorder(E, P) > 0, next);
    my(t = concat(r, [P])); if (matdet(ellheightmatrix(E, t)) > 1e-20, r = t));
  r;
}
L = readstr(fin);
{
for (ii = 1, #L,
  my(t = strsplit(L[ii], " "), m, A, w, xi, xj, E, Em, v, pts, P, r, t0 = getabstime(), y2);
  t = select(s -> #s > 0, t); if (#t < 9, next);
  m = eval(t[1]); w = eval(t[2]); xi = eval(t[3]); xj = eval(t[4]); A = if(modeA, m, m^2);
  E = ellinit([0, w - A, 0, -A * w, 0]); if (E == [], next);
  pts = [];
  foreach([xi, xj], x, y2 = x * (x - A) * (x + w); if (y2 != 0 && issquare(y2, &v), pts = concat(pts, [[x, v]])));
  Em = ellminimalmodel(E, &v);
  my(ptsm = apply(P -> ellchangepoint(P, v), pts));
  r = iferr(alarm(tmax, ellrank(Em, eff, ptsm)), e, [-1, -1, 0, []]);
  if (type(r) == "t_ERROR", r = [-1, -1, 0, []]);
  \\ bounds apart and the upper bound reaches the target: retry with more effort, seeded with the points found so far
  if (r[1] >= 0 && r[1] < minr && r[2] >= minr,
    my(r2 = iferr(alarm(3 * tmax, ellrank(Em, eff + 3, r[4])), e, 0));
    if (type(r2) == "t_VEC" && r2[1] > r[1], r = r2));
  my(Hp = -1.);
  if (r[1] >= minr,
    my(G = ellsaturation(Em, r[4], 200)); G = indep(Em, G);
    my(base = Str(outd, "/s1v-", m, "-", w));
    writeec(Str(base, "-E.ec"), Em, G, Str("s1v E: y^2 = x(x - m^2)(x + w), m = ", m, ", w = ", w));
    \\ the 2-isogenous quotients E/<T>; keep those with torsion Z/4 (A square: T = (0,0); w or A + w square: T = (-w,0))
    my(Gorig = apply(P -> ellchangepointinv(P, v), G));
    foreach([[0, 0], [A, 0], [-w, 0]], T,
      my(I = ellisogeny(E, T, 1), E2 = ellinit(I[1]), phi = I[2], Q, E2m, v2);
      E2m = ellminimalmodel(E2, &v2);
      if (elltors(E2m)[2] != [4], next);
      Q = apply(P -> ellchangepoint(ellisogenyapply(phi, P), v2), Gorig);
      Q = ellsaturation(E2m, Q, 200); Q = indep(E2m, Q);
      Hp = H(E2m);
      writeec(Str(base, "-iso", if(T[1] == 0, "0", if(T[1] == A, "A", "W")), ".ec"), E2m, Q, Str("s1v E/<T>, T = (", T[1], ",0), torsion ", elltors(E2m)[2], ", A = ", A, ", w = ", w)));
    print("FOUND ", base, " rank>=", #G, " H(E)=", H(Em), " H(Z/4)=", Hp));
  printf("%s %s %s %.4f %.4f %d %d %d %.2f\n", t[1], t[2], t[8], H(Em), Hp, r[1], r[2], #r[4], (getabstime() - t0) / 1000.);
);
}
quit;
