


library(vcfR)
#library(testthat)
context("maf")


test_that("maf works on vcfR",{
  data("vcfR_example")
  my.maf <- maf(vcf)

  expect_equal( ncol(my.maf), 4 )
})


test_that("maf handeles genotypes with missing alleles",{
  data("vcfR_test")
  vcfR_test <- vcfR_test[1, ]
  vcfR_test@gt <- cbind(vcfR_test@gt, vcfR_test@gt[, 2:3, drop=F])
  vcfR_test@gt[1, ] <- c("GT", "0/0", "0|.", "./1", ".|2", "0/1")
  my_maf <- maf(vcfR_test)
  
  expect_equal( my_maf[1, 'NA'], 3 )
  expect_equal( my_maf[1, 'Count'], 1 )
})


