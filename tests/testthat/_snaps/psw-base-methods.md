# Combining psw objects with incompatible metadata warns

    Code
      out <- c(psw1, psw2)
    Condition <propensity_coercion_warning>
      Warning in `vec_ptype2.psw.psw()`:
      Converting psw to numeric: incompatible estimands 'ate' and 'att'.
      i Metadata cannot be preserved when combining incompatible objects.
      i Use identical objects or explicitly cast to numeric to avoid this warning.

