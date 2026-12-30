structure Tests =
struct
  open Harness
  fun close name e a eps = check name (Real.abs (e - a) <= eps)

  fun run () =
    let
      val g10   = ~29404.5
      val axial = [(1, 0, g10, 0.0)]

      val () = section "axial dipole declination"
      (* Axial dipole: no east component anywhere -> declination = 0 *)
      val fv  = Magdec.field {latDeg = 45.0, lonDeg = 0.0, altKm = 0.0, coeffs = axial}
      val dec = Magdec.declination fv
      val () = close "axial dipole declination = 0" 0.0 dec 0.01

      val () = section "axial dipole inclination"
      (* For an axial dipole: tan(I) = 2 * sin(lat) / cos(lat) = 2 * tan(lat)
         At lat=45: tan(I) = 2 -> I = atan(2) ~ 63.43 degrees
         With g10 < 0 the inclination is negative in northern hemisphere by our convention
         (down component negative), so we test the absolute value. *)
      val incl    = Magdec.inclination fv
      val expectI = Math.atan2 (2.0, 1.0) * 180.0 / Math.pi
      val () = close "axial inclination |I| at lat=45" expectI (Real.abs incl) 2.0

      val () = section "total intensity identity"
      val {north = n, east = e, down = d} = fv
      val total    = Magdec.totalIntensity fv
      val computed = Math.sqrt (n*n + e*e + d*d)
      val () = close "total intensity = sqrt(N^2+E^2+Z^2)" total computed 1.0e~9

      val () = section "inclination non-zero at lat=60"
      val fv2 = Magdec.field {latDeg = 60.0, lonDeg = 0.0, altKm = 0.0, coeffs = axial}
      val i2  = Magdec.inclination fv2
      val () = check "inclination finite"        (Real.isFinite i2)
      val () = check "inclination non-zero"      (Real.abs i2 > 10.0)

      val () = section "sample coeffs"
      val () = checkInt "sample coeffs length" (1, List.length Magdec.sampleCoeffs)

      fun at (lat, lon) coeffs =
        Magdec.field {latDeg = lat, lonDeg = lon, altKm = 0.0, coeffs = coeffs}
      val lats = [90.0, 60.0, 35.0, 0.0, ~20.0, ~75.0, ~90.0]

      val () = section "Schmidt P(n,m) closed forms (altKm = 0, lonDeg = 0)"
      (* With g = 1, h = 0: down = -(n+1) P(n,m), north = dP(n,m)/dtheta and,
         with g = 0, h = 1: east = -m P(n,m)/sin(theta).
         c = cos(theta), s = sin(theta). *)
      val () = close "P20(pole) = 1" ~3.0 (#down (at (90.0, 0.0) [(2, 0, 1.0, 0.0)])) 1.0e~12
      val () = close "P20(equator) = -1/2" 1.5 (#down (at (0.0, 0.0) [(2, 0, 1.0, 0.0)])) 1.0e~12
      fun closed (name, n, m, p, dp, q) =
        let
          fun ok lat =
            let
              val th = (90.0 - lat) * Math.pi / 180.0
              val c = Math.cos th and s = Math.sin th
              val g = at (lat, 0.0) [(n, m, 1.0, 0.0)]
              val h = at (lat, 0.0) [(n, m, 0.0, 1.0)]
              fun near (e, a) = Real.abs (e - a) <= 1.0e~11
            in
              near (~ (Real.fromInt (n + 1)) * p (c, s), #down g)
              andalso near (dp (c, s), #north g)
              andalso near (~ (Real.fromInt m) * q (c, s), #east h)
            end
        in check name (List.all ok lats) end
      fun zero _ = 0.0
      val r3 = Math.sqrt 3.0 and r5 = Math.sqrt 5.0 and r6 = Math.sqrt 6.0
      val () = closed ("P20", 2, 0, fn (c, _) => (3.0*c*c - 1.0) / 2.0,
                       fn (c, s) => ~3.0*c*s, zero)
      val () = closed ("P21", 2, 1, fn (c, s) => r3*s*c,
                       fn (c, s) => r3*(c*c - s*s), fn (c, _) => r3*c)
      val () = closed ("P22", 2, 2, fn (_, s) => r3/2.0*s*s,
                       fn (c, s) => r3*s*c, fn (_, s) => r3/2.0*s)
      val () = closed ("P30", 3, 0, fn (c, _) => (5.0*c*c*c - 3.0*c) / 2.0,
                       fn (c, s) => (3.0*s - 15.0*c*c*s) / 2.0, zero)
      val () = closed ("P31", 3, 1, fn (c, s) => r6/4.0*s*(5.0*c*c - 1.0),
                       fn (c, s) => r6/4.0*(c*(5.0*c*c - 1.0) - 10.0*c*s*s),
                       fn (c, _) => r6/4.0*(5.0*c*c - 1.0))
      val () = closed ("P42", 4, 2, fn (c, s) => r5/4.0*s*s*(7.0*c*c - 1.0),
                       fn (c, s) => r5/4.0*(2.0*s*c*(7.0*c*c - 1.0) - 14.0*c*s*s*s),
                       fn (c, s) => r5/4.0*s*(7.0*c*c - 1.0))

      val () = section "east component at the poles"
      val dipole = [(1, 0, ~29404.5, 0.0), (1, 1, ~1450.9, 4652.5)]
      val np = at (90.0, 0.0) dipole
      val () = close "north pole east" ~4652.5 (#east np) 1.0e~6
      val () = close "north pole H" (Math.sqrt (1450.9*1450.9 + 4652.5*4652.5))
                 (Magdec.horizontalIntensity np) 1.0e~6
      val () = close "south pole east" ~4652.5 (#east (at (~90.0, 0.0) dipole)) 1.0e~6
      val () = close "east is continuous at the pole"
                 (#east (at (89.999999, 40.0) dipole)) (#east (at (90.0, 40.0) dipole)) 1.0e~2

      val () = section "input validation"
      fun badCoeff (n, m) =
        check ("BadCoeff (" ^ Int.toString n ^ ", " ^ Int.toString m ^ ")")
          ((ignore (at (45.0, 0.0) [(2, 0, 1.0, 0.0), (n, m, 1.0, 0.0)]); false)
           handle Magdec.BadCoeff nm => nm = (n, m) | _ => false)
      val () = List.app badCoeff [(1, 5), (1, 2), (2, ~1), (0, 0), (~1, 0)]
      fun badPos name (lat, lon, alt) =
        check ("BadPosition " ^ name)
          ((ignore (Magdec.field {latDeg = lat, lonDeg = lon, altKm = alt, coeffs = axial}); false)
           handle Magdec.BadPosition => true | _ => false)
      val inf = Real.posInf
      val () = badPos "lat above 90" (90.5, 0.0, 0.0)
      val () = badPos "lat below -90" (~90.5, 0.0, 0.0)
      val () = badPos "Earth's centre" (45.0, 0.0, ~6371.2)
      val () = badPos "infinite lat" (inf, 0.0, 0.0)
      val () = badPos "infinite lon" (0.0, inf, 0.0)
      val () = badPos "NaN lon" (0.0, inf - inf, 0.0)
      val () = badPos "infinite alt" (0.0, 0.0, inf)
    in
      Harness.run ()
    end
end
