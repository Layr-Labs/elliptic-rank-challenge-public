\\ filt.gp: kubg lines "p q s1 s2 s3 Hint" -> minimal model, Hmin < HCAP, root number == WSIGN (0 = any)
\\ output: "p q s1 s2 s3 Hmin w a1 a2 a3 a4 a6"
default(parisize, 100000000);
default(parisizemax, 4000000000);
read("/root/yukon/ec-rank/submission/search/terrapinelf/fam.gp");
fam = eval(getenv("FAM"));
fm = famload("/root/yukon/ec-rank/submission/search/gpu-table-sieve/src/fams.txt", fam);
hcap = eval(getenv("HCAP"));
wsign = if(getenv("WSIGN"), eval(getenv("WSIGN")), 0);
L = readstr(getenv("IN"));
{
for(ii = 1, #L,
  my(tok = select(s -> #s > 0, strsplit(L[ii], " ")), p, q, E, Em, Hm, w);
  if(#tok < 6, next);
  p = eval(tok[1]); q = eval(tok[2]);
  E = ellinit(famcurve(fm, p, q)); if(E == [], next);
  Em = ellminimalmodel(E);
  Hm = H(Em);
  if(Hm >= hcap, next);
  w = ellrootno(Em);
  if(wsign != 0 && w != wsign, next);
  printf("%s %s %s %s %s %.6f %d %s\n", tok[1], tok[2], tok[3], tok[4], tok[5], Hm, w, strjoin(apply(x -> Str(x), Em[1..5]), " "));
);
}
quit;
