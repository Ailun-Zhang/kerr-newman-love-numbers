(* Exact checks of the reflected radial map, followed by finite Laurent tests.
   Here q = i a m and I' = 1/Delta. The symbolic identities work off Delta = 0
   with N = (ell+j)!/(ell-j)! nonzero. No kernel state is required. *)
Module[{xx, dd, qq, ll, lam, del, norm, check, residuals, example, tests},
  lam = ll (ll + 1);
  del = xx^2 - dd^2;
  norm[j_] := Product[ll - j + h, {h, 1, 2 j}];
  check[j_] := Module[{reduce, jet, diff, v, v1, v2, vj, nj},
    nj = norm[j];
    (* A row {A,B} represents A W + B W', W(x) = U_R(-x).
       The argument w of diff is the derivative weight of exp(w I). *)
    reduce[f_] := Map[Factor[Together[#]] &, f];
    diff[row_, w_] := reduce[D[row, xx] + row .
        {{0, 1}, {(lam - j (j - 1))/del, (2 (j - 1) xx + 2 qq)/del}}
        + (w/del) row];
    jet = Nest[diff[#, 0] &, {1, 0}, 2 j];
    v = reduce[del^j jet/nj];
    v1 = diff[v, -2 qq];
    v2 = diff[v1, -2 qq];
    vj = Nest[diff[#, -2 qq] &, v2, 2 j - 2];
    Join[reduce[del v2 + (2 (1 - j) xx + 2 qq) v1 - (lam - j (j - 1)) v],
         reduce[vj - {nj/del^j, 0}]]];
  residuals = Flatten[Table[check[j], {j, 1, 2}]];

  (* Construct the monic R directly and compare with the leading decay
     of R - A computed from the reversed derivative and the full phase. *)
  example[j_, ell_, d0_, q0_] := Module[{p = ell + j, b0 = 2 ell + 1, c,
      k, rr, va, phase, residual, zz},
    c[-1] = 0;
    c[0] = 1;
    Do[c[h] = Together[(d0^2 (p-h+2) (p-h+1) c[h-2] -
        2 q0 (p-h+1) c[h-1])/(h (h-2 ell-1))], {h, 1, p}];
    rr = Sum[c[h] xx^(p-h), {h, 0, p}];
    phase = Normal[Series[Exp[2 q0 ArcTanh[d0 zz]/d0], {zz, 0, b0}]];
    va = (-1)^p (xx^2-d0^2)^j D[rr /. xx -> -xx, {xx, 2 j}]/
        Product[ell-j+h, {h, 1, 2 j}];
    k = -q0 (-1)^j 4^ell (ell+j)! (ell-j)! (ell!)^2/
        ((2 ell+1)! (2 ell)!) Product[d0^2-q0^2/h^2, {h, 1, ell}];
    residual = Expand[zz^p ((rr /. xx -> 1/zz)-phase (va /. xx -> 1/zz))
        - 2 k zz^b0];
    AllTrue[Table[Coefficient[residual, zz, h], {h, 0, b0}], TrueQ[# == 0] &]];
  tests = Flatten[Table[example[j, ell, 4/5, I m0 3/5],
      {j, 1, 2}, {ell, j, 10}, {m0, {-1, 1}}]];
  <|"ODE and reverse projection residuals" -> residuals,
    "Exact m=+/-1 Laurent tests" -> Counts[tests],
    "Passed" -> (residuals === ConstantArray[0, 8] && tests === ConstantArray[True, 38])|>
]
