read("fam.gp");
F = eval(getenv("FAM"));
fm = famload("../gpu-table-sieve/src/fams.txt", F);
print(fm);
{
for (B = 1, 6, my(q = 10^B \ 3 + 1, p = 10^B \ 7 + 1); while (gcd(p,q) > 1, p++);
  my(a = famcurve(fm, p, q), E = ellinit(a));
  if (E == [] , next);
  my(Em = ellminimalmodel(E));
  print(B, " ", p, "/", q, " Hint=", H(E), " Hmin=", H(Em), " tors=", elltors(Em)[2]));
}
