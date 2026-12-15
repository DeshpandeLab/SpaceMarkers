# One pair with a missing gene symbol must not affect the other pairs' scores.

make_lr_inputs <- function() {
    pairs <- c("L1-R1", "L1-R2", "L2-R2", "L3-R3")
    list(
        lr_pairs = data.frame(
            ligand.symbol = c("L1", "L1", "L2", "L3"),
            receptor.symbol = c("R1", "R2", "R2", "R3"),
            row.names = pairs),
        ligand = matrix(c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8), ncol = 2,
                        dimnames = list(pairs, c("A_near_B", "B_near_A"))),
        receptor = matrix(c(0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1), ncol = 2,
                          dimnames = list(pairs, c("A", "B"))))
}

test_that("pairs with a missing symbol do not turn other LR scores NA", {
    x <- make_lr_inputs()
    keep <- 1:3
    for (method in c("geometric_mean", "arithmetic_mean")) {
        expected <- calculate_lr_scores(
            x$ligand[keep, ], x$receptor[keep, ],
            lr_pairs = x$lr_pairs[keep, ], method = method)
        expect_false(anyNA(expected))
        for (column in c("ligand.symbol", "receptor.symbol")) {
            for (missing_symbol in c("", " ", NA)) {
                lr_pairs <- x$lr_pairs
                lr_pairs[4, column] <- missing_symbol
                expect_warning(
                    res <- calculate_lr_scores(x$ligand, x$receptor,
                                               lr_pairs = lr_pairs,
                                               method = method),
                    "1 of 4 LR pairs")
                expect_equal(res[keep, ], expected[keep, ])
                expect_true(all(is.na(res[4, ])))
            }
        }
    }
})

test_that("complete LR pairs are scored without a warning", {
    x <- make_lr_inputs()
    expect_no_warning(
        res <- calculate_lr_scores(x$ligand, x$receptor,
                                   lr_pairs = x$lr_pairs))
    expect_false(anyNA(res))
})

test_that("negative ligand scores give 0 by default and signed scores on request", {
    x <- make_lr_inputs()
    positive <- calculate_lr_scores(x$ligand, x$receptor, lr_pairs = x$lr_pairs)
    ligand <- x$ligand
    ligand[1, ] <- -ligand[1, ]
    ligand[2, 1] <- NA

    expect_no_warning(
        res <- calculate_lr_scores(ligand, x$receptor, lr_pairs = x$lr_pairs))
    expect_equal(unname(res[1, ]), c(0, 0))
    expect_true(is.na(res[2, 1]))
    expect_equal(res[3:4, ], positive[3:4, ])

    expect_no_warning(
        signed <- calculate_lr_scores(ligand, x$receptor,
                                      lr_pairs = x$lr_pairs,
                                      ligand_test = "two.sided"))
    expect_equal(signed[1, ], -positive[1, ])
    expect_true(is.na(signed[2, 1]))
    expect_equal(signed[3:4, ], positive[3:4, ])
})

test_that("ligand_test does not change arithmetic mean scores", {
    x <- make_lr_inputs()
    x$ligand[1, ] <- -x$ligand[1, ]
    score <- function(test) {
        calculate_lr_scores(x$ligand, x$receptor, lr_pairs = x$lr_pairs,
                            method = "arithmetic_mean", weighted = FALSE,
                            ligand_test = test)
    }
    expect_equal(score("greater"), score("two.sided"))
    expect_equal(unname(score("greater")[1, 1]),
                 unname((x$ligand[1, 1] + x$receptor[1, "B"]) / 2))
})
