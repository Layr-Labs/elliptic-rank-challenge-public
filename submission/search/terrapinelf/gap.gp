read("fam.gp");
F = eval(getenv("FAM"));
fm = famload("../gpu-table-sieve/src/fams.txt", F);
{
my(mx = -1, mn = 99, cnt = 0, hist = Map());
for (q = 1, 60, for (p = -120, 120, if (gcd(p, q) != 1, next);
  my(a = famcurve(fm, p, q), E = iferr(ellinit(a), e, []));
  if (E == [] || E.disc == 0, next);
  my(Em = ellminimalmodel(E, &v), g = round((H(E) - H(Em)) / log(2) * 100) / 100.);
  cnt++; mx = max(mx, H(E) - H(Em)); mn = min(mn, H(E) - H(Em));
  if (mapisdefined(hist, g), mapput(hist, g, mapget(hist, g) + 1), mapput(hist, g, 1))));
print(F, " n=", cnt, " gap min ", mn, " max ", mx, " hist(in ln2 units) ", Mat(hist));
}
