\\ load Kubert family blocks from fams.txt (format of gpu-table-sieve/src/fams.txt)
famload(fn, F) = {
  my(L = readstr(fn), cur = -1, d = 0, A = vector(6, i, 0), wt = 0, found = 0);
  for (k = 1, #L,
    my(w = strsplit(L[k], " "));
    w = select(x -> x != "", w);
    if (#w == 0, next);
    if (w[1] == "FAM", if (found, break); if (eval(w[2]) == F, found = 1; d = eval(w[3])); next);
    if (!found, next);
    my(idx = eval(concat(Vec(w[1])[2..#Vec(w[1])])), n = eval(w[2]));
    A[idx] = sum(j = 0, n - 1, eval(w[3 + j]) * 't^j));
  [d, A];
}
famcurve(fm, p, q) = {
  my(d = fm[1], A = fm[2], a = vector(5));
  my(ix = [1, 2, 3, 4, 6]);
  for (k = 1, 5, my(i = ix[k], P = A[i]);
    a[k] = if (P == 0, 0, q^(i*d) * subst(P, 't, p/q)));
  a;
}
H(E) = my(c4 = E.c4, c6 = E.c6); log(max(abs(c4)^3, c6^2)) / 12.;
