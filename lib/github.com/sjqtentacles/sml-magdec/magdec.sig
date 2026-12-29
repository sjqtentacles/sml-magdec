signature MAGDEC =
sig
  type coeff = int * int * real * real

  (* Raised by [field] for a coefficient whose (n, m) is not 1 <= n, 0 <= m <= n. *)
  exception BadCoeff of int * int

  (* Raised by [field] unless latDeg is in [-90, 90], altKm > -6371.2 (the
     point is not at or below the Earth's centre) and all three are finite. *)
  exception BadPosition

  val field : {latDeg: real, lonDeg: real, altKm: real, coeffs: coeff list}
           -> {north: real, east: real, down: real}

  val declination         : {north: real, east: real, down: real} -> real
  val inclination         : {north: real, east: real, down: real} -> real
  val horizontalIntensity : {north: real, east: real, down: real} -> real
  val totalIntensity      : {north: real, east: real, down: real} -> real

  val sampleCoeffs : coeff list
end
