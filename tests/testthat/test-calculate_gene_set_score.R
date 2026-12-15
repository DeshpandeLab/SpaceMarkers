make_im_scores <- function(effects) {
    data.frame(gene = names(effects), effect_size = unname(effects),
               cell_interaction = "T_near_B")
}

test_that("a negative gene makes a geometric mean set score negative", {
    sets <- list(A_B = c("A", "B"), A_B_C = c("A", "B", "C"))
    res <- calculate_gene_set_score(make_im_scores(c(A = 1, B = 1, C = -0.5)),
                                    gene_sets = sets)
    # A and B are in two sets (weight 1/2 each), C in one (weight 1)
    expect_equal(res["A_B", 1], 1)
    expect_equal(res["A_B_C", 1], -sqrt(0.5))
})

test_that("geometric mean set scores handle sign, zero and NA", {
    score <- function(...) {
        effects <- c(...)
        expect_no_warning(
            res <- calculate_gene_set_score(make_im_scores(effects),
                                            gene_sets = list(s = names(effects)),
                                            method = "geometric_mean"))
        unname(res["s", 1])
    }
    expect_equal(score(A = 0.4, B = 0.9), 0.6)
    expect_equal(score(A = -0.3), -0.3)
    # two negatives must not cancel out
    expect_equal(score(A = -0.4, B = -0.9), -0.6)
    expect_equal(score(A = 0.5, B = 0), 0)
    expect_true(is.na(score(A = 0.5, B = NA)))
    expect_true(is.na(score(A = -0.5, B = NA)))
})

test_that("arithmetic mean set scores are unchanged by negative genes", {
    res <- calculate_gene_set_score(make_im_scores(c(A = 1, B = -0.5)),
                                    gene_sets = list(s = c("A", "B")),
                                    method = "arithmetic_mean")
    expect_equal(unname(res["s", 1]), 0.25)
})
