structure Magdec :> MAGDEC =
struct
  type coeff = int * int * real * real

  exception BadCoeff of int * int
  exception BadPosition

  val earthA = 6371.2
  val pi     = Math.pi

  fun deg2rad d = d * pi / 180.0

  (* Index into flat triangular array: row n, column m (0 <= m <= n) *)
  fun idx n m = n * (n + 1) div 2 + m

  (* Build Schmidt quasi-normal associated Legendre polynomials P(n,m), their
     theta-derivatives dP/dtheta and, for m >= 1, Q(n,m) = P(n,m)/sinT, for
     n = 0..nMax. Q has its own recurrence so that it stays finite at the
     poles, where sinT = 0; entries with m = 0 are left at zero.
     cosT = cos(colatitude), sinT = sin(colatitude).

     Recurrences used (Schmidt semi-normalized):
       P(0,0) = 1
       P(1,0) = cosT                   dP(1,0)/dT = -sinT
       P(1,1) = sinT                   dP(1,1)/dT =  cosT
       P(n,n) = f_nn * sinT * P(n-1,n-1)
       P(n,m) = a_nm * cosT * P(n-1,m) - b_nm * P(n-2,m)   for 0 <= m <= n-1
       Q(1,1) = 1
       Q(n,n) = f_nn * sinT * Q(n-1,n-1)
       Q(n,m) = as P(n,m)                                  for 1 <= m <= n-1
     where
       f_nn  = sqrt((2n-1)/(2n))
       a_nm  = (2n-1) / sqrt(n^2-m^2)
       b_nm  = sqrt(((n-1)^2-m^2) / (n^2-m^2))
  *)
  fun schmidtP nMax (cosT : real) (sinT : real) =
    let
      val sz = (nMax + 2) * (nMax + 3) div 2
      val p  = Array.array (sz, 0.0)
      val dp = Array.array (sz, 0.0)
      val q  = Array.array (sz, 0.0)
      fun gp n m    = Array.sub  (p,  idx n m)
      fun gdp n m   = Array.sub  (dp, idx n m)
      fun gq n m    = Array.sub  (q,  idx n m)
      fun sp n m v  = Array.update (p,  idx n m, v)
      fun sdp n m v = Array.update (dp, idx n m, v)
      fun sq n m v  = Array.update (q,  idx n m, v)

      val () = sp  0 0 1.0
      val () = sdp 0 0 0.0

      fun buildN n =
        if n > nMax then ()
        else (
          if n = 1 then (
            sp  1 0 cosT;   sdp 1 0 (~sinT);
            sp  1 1 sinT;   sdp 1 1 cosT;
            sq  1 1 1.0
          ) else (
            (* diagonal term P(n,n) *)
            let
              val fnn  = Math.sqrt (Real.fromInt (2*n - 1) / Real.fromInt (2*n))
              val pnn1 = gp  (n-1) (n-1)
              val dpnn1 = gdp (n-1) (n-1)
            in
              sp  n n (fnn * sinT * pnn1);
              sdp n n (fnn * (cosT * pnn1 + sinT * dpnn1));
              sq  n n (fnn * sinT * gq (n-1) (n-1))
            end;
            (* off-diagonal terms P(n,m) for m = 0..n-1 *)
            let
              fun buildM m =
                if m > n - 1 then ()
                else (
                  let
                    val nm2  = Real.fromInt ((n-m) * (n+m))   (* (n-m)(n+m) = n^2-m^2 *)
                    val a    = Real.fromInt (2*n - 1) / Math.sqrt nm2
                    val pnm1m = gp  (n-1) m
                    val dpnm1m = gdp (n-1) m
                    val b    = Math.sqrt (Real.fromInt ((n-1-m) * (n-1+m)) / nm2)
                    (* P(n-2,m) does not exist for m = n-1, where b = 0 *)
                    fun prev2 g = if m > n - 2 then 0.0 else b * g (n-2) m
                  in
                    sp  n m (a * cosT * pnm1m - prev2 gp);
                    sdp n m (a * (cosT * dpnm1m - sinT * pnm1m) - prev2 gdp);
                    if m >= 1 then sq n m (a * cosT * gq (n-1) m - prev2 gq) else ();
                    buildM (m + 1)
                  end
                )
            in buildM 0 end
          );
          buildN (n + 1)
        )

      val () = buildN 1
    in
      (p, dp, q)
    end

  fun field {latDeg, lonDeg, altKm, coeffs} =
    let
      val () =
        if Real.isFinite latDeg andalso Real.isFinite lonDeg
           andalso Real.isFinite altKm
           andalso latDeg >= ~90.0 andalso latDeg <= 90.0
           andalso earthA + altKm > 0.0
        then () else raise BadPosition
      val () =
        List.app (fn (n, m, _, _) =>
          if n >= 1 andalso m >= 0 andalso m <= n then ()
          else raise BadCoeff (n, m)) coeffs

      val colat = deg2rad (90.0 - latDeg)
      val lon   = deg2rad lonDeg
      val cosT  = Math.cos colat
      val sinT  = Math.sin colat
      val r     = earthA + altKm

      val nMax  = List.foldl (fn ((n, _, _, _), mx) => if n > mx then n else mx) 1 coeffs
      val (pArr, dpArr, qArr) = schmidtP nMax cosT sinT

      fun gp  n m = Array.sub (pArr,  idx n m)
      fun gdp n m = Array.sub (dpArr, idx n m)
      fun gq  n m = Array.sub (qArr,  idx n m)

      (* Accumulate field components in spherical (r, theta, phi) NED convention:
           B_r     = sum (n+1) * (a/r)^{n+2} * (g cos(ml) + h sin(ml)) * P(n,m)
           B_theta = sum        (a/r)^{n+2} * (g cos(ml) + h sin(ml)) * dP(n,m)/dtheta
           B_phi   = sum        (a/r)^{n+2} * m * (g sin(ml) - h cos(ml)) * Q(n,m)
         with Q(n,m) = P(n,m)/sinT, finite at the poles.
         North = -B_theta, East = B_phi, Down = B_r *)
      val sumBr     = ref 0.0
      val sumBtheta = ref 0.0
      val sumBphi   = ref 0.0

      val () = List.app (fn (n, m, gnm, hnm) =>
        let
          val ratio  = Math.pow (earthA / r, Real.fromInt (n + 2))
          val mReal  = Real.fromInt m
          val mLon   = mReal * lon
          val cosMl  = Math.cos mLon
          val sinMl  = Math.sin mLon
          val ghCos  = gnm * cosMl + hnm * sinMl  (* g*cos(ml) + h*sin(ml) *)
          val ghSin  = gnm * sinMl - hnm * cosMl  (* g*sin(ml) - h*cos(ml) *)
          val pnm    = gp  n m
          val dpnm   = gdp n m
        in
          sumBr     := !sumBr     + Real.fromInt (n + 1) * ratio * ghCos * pnm;
          sumBtheta := !sumBtheta + ratio * ghCos * dpnm;
          sumBphi   := !sumBphi   + ratio * mReal * ghSin * gq n m
        end) coeffs

      (* North = (1/r)*dV/dtheta = sumBtheta
         East  = B_phi = sumBphi
         Down  = dV/dr = -sumBr  (outward B_r negated gives downward Z) *)
      val north = !sumBtheta
      val east  = !sumBphi
      val down  = ~ (!sumBr)
    in
      {north = north, east = east, down = down}
    end

  fun declination {north, east, down = _} =
    Math.atan2 (east, north) * 180.0 / pi

  fun inclination {north, east, down} =
    let val h = Math.sqrt (north * north + east * east)
    in Math.atan2 (down, h) * 180.0 / pi end

  fun horizontalIntensity {north, east, down = _} =
    Math.sqrt (north * north + east * east)

  fun totalIntensity {north, east, down} =
    Math.sqrt (north * north + east * east + down * down)

  (* Axial dipole only: g10 = -29404.5 nT (WMM2020 approximation) *)
  val sampleCoeffs : coeff list = [(1, 0, ~29404.5, 0.0)]
end
