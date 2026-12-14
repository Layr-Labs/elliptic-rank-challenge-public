\\ post_v1.gp: verify a Z/3 candidate (a = 3u, b = N): minimal model, torsion, z3sel bound, ellrank points, write .ec
\\ call: gp -q -s 2G with A, B, TAG, OUTDIR set via readstr? -> use default via env: we read "cand_in.gp" lines
\\ uses z3sel.gp (kaankolcu, submission 8def9ee8) for the Selmer bound
read("z3sel.gp");
post(a, b, tag, outdir, eff) = {
  my(E = ellinit([a,0,b,0,0]), M, t, H, bnd, r, pts, f, ind, R);
  M = ellminimalmodel(E);
  H = max(log(abs(M.c4))/4, log(abs(M.c6))/6);
  t = elltors(M);
  bnd = z3boundab(a, b);
  printf("CAND %s ainvs=%s H=%.6f tors=%s z3bound=%s\n", tag, Str(M[1..5]), H, Str(t[2]), Str(bnd));
  if (t[2] != [3], print("TORSION_FAIL ", tag); return(0));
  setrand(13042026);
  r = ellrank(M, eff);
  printf("RANK %s %s npts=%d\n", tag, Str(r[1..3]), #r[4]);
  pts = r[4];
  if (#pts == 0, return(0));
  R = ellheightmatrix(M, pts); 
  printf("REG %s det=%.6g\n", tag, matdet(R));
  f = Str(outdir, "/", tag, ".ec");
  write(f, Str("E ", M[1], " ", M[2], " ", M[3], " ", M[4], " ", M[5]));
  for (j = 1, #pts, write(f, Str("P ", pts[j][1], " ", pts[j][2])));
  printf("WROTE %s\n", f);
  #pts };
