context("test model runs")

test_that("default model run",{
  skip_on_cran()
  
  # no atmospheric pressure given
  expect_warning(rpmodel( 
    tc             = 20,
    vpd            = 1000,
    co2            = 400,
    fapar          = 1,
    ppfd           = 300,
    elv            = 0,
    kphio          = 0.049977,
    beta           = 146,
    c4             = FALSE,
    method_jmaxlim = "none",
    do_ftemp_kphio = FALSE,
    do_soilmstress = FALSE,
    verbose        = TRUE
  ))
  
  out_pmodel <- rpmodel( 
    tc             = 20,
    vpd            = 1000,
    co2            = 400,
    fapar          = 1,
    ppfd           = 300,
    elv            = 0,
    kphio          = 0.049977,
    beta           = 146,
    patm           = 1024,
    c4             = FALSE,
    method_jmaxlim = "none",
    do_ftemp_kphio = FALSE,
    do_soilmstress = FALSE,
    verbose        = TRUE
  )
  
  # output must be a list
  expect_type(out_pmodel, "list")
  
  # kphio temp
  out_pmodel_kphio <- rpmodel( 
    tc             = 20,
    vpd            = 1000,
    co2            = 400,
    fapar          = 1,
    ppfd           = 300,
    elv            = 0,
    kphio          = 0.049977,
    beta           = 146,
    patm           = 1024,
    c4             = FALSE,
    method_jmaxlim = "none",
    do_ftemp_kphio = TRUE,
    do_soilmstress = FALSE,
    verbose        = TRUE
  )
  
  # output must be a list
  expect_type(out_pmodel_kphio, "list")
  
  # for c4 run, assimilation and GPP are not identical
  # results in error (tests routine, not sure if
  # settings are meaningful)
  expect_warning(
    rpmodel( 
      tc             = 20,
      vpd            = 1000,
      co2            = 400,
      fapar          = 1,
      ppfd           = 300,
      elv            = 0,
      kphio          = 0.049977,
      beta           = 146,
      patm           = 1024,
      c4             = TRUE,
      method_jmaxlim = "none",
      do_ftemp_kphio = FALSE,
      do_soilmstress = FALSE,
      verbose        = TRUE
    )
  )
  
  # enables soil moisture stress routine
  out_rpmodel_soilm <- rpmodel( 
      tc             = 20,
      vpd            = 1000,
      co2            = 400,
      fapar          = 1,
      ppfd           = 300,
      elv            = 0,
      kphio          = 0.049977,
      beta           = 146,
      patm           = 1024,
      c4             = FALSE,
      soilm          = 1,
      method_jmaxlim = "wang17",
      do_ftemp_kphio = FALSE,
      do_soilmstress = TRUE,
      verbose        = TRUE
    )
  
  # check model output
  expect_type(out_rpmodel_soilm, "list")
})

test_that("jmax wang17",{
  skip_on_cran()
  
  
  out_pmodel <- rpmodel( 
    tc             = 20,
    vpd            = 1000,
    co2            = 400,
    fapar          = 1,
    ppfd           = 300,
    elv            = 0,
    kphio          = 0.049977,
    beta           = 146,
    patm           = 1024,
    c4             = FALSE,
    method_jmaxlim = "wang17",
    do_ftemp_kphio = FALSE,
    do_soilmstress = FALSE,
    verbose        = TRUE
  )
  
  # output must be a list (no atmosphere warning)
  expect_type(out_pmodel, "list")
})

test_that("jmax smith19",{
  skip_on_cran()
  
  
  out_pmodel <- rpmodel( 
    tc             = 20,
    vpd            = 1000,
    co2            = 400,
    fapar          = 1,
    ppfd           = 300,
    elv            = 0,
    kphio          = 0.049977,
    beta           = 146,
    patm           = 1024,
    c4             = FALSE,
    method_jmaxlim = "smith19",
    do_ftemp_kphio = FALSE,
    do_soilmstress = FALSE,
    verbose        = TRUE
  )
  
  # output must be a list (no atmosphere warning)
  expect_type(out_pmodel, "list")
})

test_that("rpmodel returns NA without warnings for sub-zero temperatures", {
  skip_on_cran()

  expect_silent(
    out_cold <- rpmodel(
      tc     = -45,
      vpd    = 1000,
      co2    = 400,
      fapar  = 1,
      ppfd   = 300,
      elv    = 0
    )
  )
  expect_type(out_cold, "list")
  temp_vars <- setdiff(names(out_cold), "ca")
  expect_true(all(is.na(unlist(out_cold[temp_vars]))))

  expect_silent(
    out_vec <- rpmodel(
      tc     = c(-45, -1, 0, 20),
      vpd    = 1000,
      co2    = 400,
      fapar  = 1,
      ppfd   = 300,
      elv    = 0
    )
  )
  expect_equal(is.na(out_vec$gpp), c(TRUE, TRUE, FALSE, FALSE))
  expect_equal(is.na(out_vec$ns_star), c(TRUE, TRUE, FALSE, FALSE))
  expect_true(all(is.finite(out_vec$gpp[3:4])))

  expect_silent(
    out_c4_cold <- rpmodel(
      tc             = -45,
      vpd            = 1000,
      co2            = 400,
      fapar          = 1,
      ppfd           = 300,
      elv            = 0,
      c4             = TRUE,
      do_ftemp_kphio = FALSE
    )
  )
  expect_true(is.na(out_c4_cold$gpp))
  expect_true(is.na(out_c4_cold$vcmax))

  out_c4 <- suppressWarnings(
    rpmodel(
      tc             = c(-45, 20),
      vpd            = 1000,
      co2            = 400,
      fapar          = 1,
      ppfd           = 300,
      elv            = 0,
      c4             = TRUE,
      do_ftemp_kphio = FALSE
    )
  )
  expect_equal(is.na(out_c4$gpp), c(TRUE, FALSE))
  expect_equal(is.na(out_c4$vcmax), c(TRUE, FALSE))
  expect_true(is.finite(out_c4$gpp[2]))

  out_c4_kphio_warm <- suppressWarnings(
    rpmodel(
      tc             = 20,
      vpd            = 1000,
      co2            = 400,
      fapar          = 1,
      ppfd           = 300,
      elv            = 0,
      kphio          = c(0.8, 1.0),
      c4             = TRUE,
      do_ftemp_kphio = FALSE
    )
  )
  expect_length(out_c4_kphio_warm$gpp, 2)
  expect_true(all(is.finite(out_c4_kphio_warm$gpp)))
  expect_equal(out_c4_kphio_warm$gpp[1] / out_c4_kphio_warm$gpp[2], 0.8)

  expect_silent(
    out_c4_kphio_cold <- rpmodel(
      tc             = -45,
      vpd            = 1000,
      co2            = 400,
      fapar          = 1,
      ppfd           = 300,
      elv            = 0,
      kphio          = c(0.8, 1.0),
      c4             = TRUE,
      do_ftemp_kphio = FALSE
    )
  )
  expect_identical(out_c4_kphio_cold$gpp, c(NA_real_, NA_real_))
  expect_identical(out_c4_kphio_cold$vcmax, c(NA_real_, NA_real_))

  expect_silent(
    out_all_cold <- rpmodel(
      tc     = c(-45, -1),
      vpd    = 1000,
      co2    = 400,
      fapar  = 1,
      ppfd   = 300,
      elv    = 0
    )
  )
  expect_identical(out_all_cold$gpp, c(NA_real_, NA_real_))
})
