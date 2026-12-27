library(testthat)
library(Claddis)

# Subfunction to write a tree out, reinsert taxa, and read the resulting Newick string(s) back in:
reinsert <- function(newick, str_taxa, multiple_placement_option = "exclude") {
  input_file <- tempfile(fileext = ".tre")
  output_file <- tempfile(fileext = ".tre")
  on.exit(unlink(x = c(input_file, output_file)))
  writeLines(text = newick, con = input_file)
  safe_taxonomic_reinsertion(input_filename = input_file, output_filename = output_file, str_taxa = str_taxa, multiple_placement_option = multiple_placement_option)
  readLines(con = output_file)
}

# Subfunction to build an STR table from junior, senior, rule triplets:
make_str_taxa <- function(...) matrix(data = c(...), ncol = 3, byrow = TRUE, dimnames = list(c(), c("junior", "senior", "rule")))

test_that("safe_taxonomic_reinsertion only matches whole taxon names", {
  tree <- "((Genus_species,Genus_species_area2),(Other_a,Other_b));"

  # Single position:
  expect_equal(reinsert(tree, make_str_taxa("Junior_x", "Genus_species", "1", "Junior_y", "Other_a", "1")), "(((Junior_x,Genus_species),Genus_species_area2),((Junior_y,Other_a),Other_b));")

  # Single polytomy:
  expect_equal(reinsert(tree, make_str_taxa("J1", "Genus_species", "1", "J2", "Genus_species", "1", "J2", "J1", "1")), "(((Genus_species,J1,J2),Genus_species_area2),(Other_a,Other_b));")

  # Random placement, where name is the end of another name:
  expect_equal(reinsert("((species_a,Genus_species_a),Other_b);", make_str_taxa("J1", "species_a", "1", "J1", "species_a", "1"), "random"), "(((J1,species_a),Genus_species_a),Other_b);")

  # Name containing a regular expression character:
  expect_equal(reinsert("((A.b,Axb),C);", make_str_taxa("J1", "A.b", "1", "J2", "C", "1")), "(((J1,A.b),Axb),(J2,C));")
})

test_that("safe_taxonomic_reinsertion works with a single row STR table", {
  expect_equal(reinsert("((A,B),C);", make_str_taxa("J1", "A", "1")), "(((J1,A),B),C);")
})

test_that("safe_taxonomic_reinsertion random option works with branch lengths", {
  expect_true(reinsert("((A:1,B:2):1,C:3);", make_str_taxa("J1", "A", "1", "J1", "B", "1"), "random") %in% c("(((J1,A):1,B:2):1,C:3);", "((A:1,(J1,B):2):1,C:3);"))
})
