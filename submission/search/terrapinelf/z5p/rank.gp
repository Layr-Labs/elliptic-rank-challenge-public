\\ rank.gp: lines from filt (deduped): "p q s1 s2 s3 Hmin w a1..a6" -> ellrank; write .ec when lb >= MINR
default(parisize, 200000000);
default(parisizemax, 8000000000);
minr = eval(getenv("MINR"));
effort = if(getenv("EFFORT"), eval(getenv("EFFORT")), 1);
tmax = if(getenv("TMAX"), eval(getenv("TMAX")), 120);
outdir = getenv("OUTDIR");
L = readstr(getenv("IN"));
cstr(x) = if(denominator(x) == 1, Str(numerator(x)), Str(numerator(x), "/", denominator(x)));
{
for(ii = 1, #L,
  my(tok = select(s -> #s > 0, strsplit(L[ii], " ")), a, E, r, t0, pts, fname, lb, ub);
  if(#tok < 12, next);
  a = vector(5, k, eval(tok[7 + k]));
  E = ellinit(a);
  t0 = getabstime();
  r = iferr(alarm(tmax, ellrank(E, effort)), e, [-1, -1, 0, []]);
  if(type(r) == "t_ERROR", r = [-1, -1, 0, []]);
  lb = r[1]; ub = r[2]; pts = r[4];
  printf("%s %s %s %s %s %s %d %d %d %.2f\n", tok[1], tok[2], tok[3], tok[4], tok[5], tok[6], lb, ub, #pts, (getabstime() - t0)/1000.);
  if(lb >= minr,
    pts = ellsaturation(E, pts, 100);
    fname = Str(outdir, "/r", #pts, "-", tok[1], "_", tok[2], ".ec");
    write(fname, "E ", strjoin(apply(s -> Str(s), a), " "));
    for(m = 1, #pts, write(fname, "P ", cstr(pts[m][1]), " ", cstr(pts[m][2])));
    write(fname, "#CLAIM rank=", #pts);
    print("FOUND ", fname, " H=", tok[6], " lb=", lb, " ub=", ub);
  );
);
}
quit;
