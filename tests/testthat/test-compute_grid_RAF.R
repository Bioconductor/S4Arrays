
test_that("compute_grid_RAF()", {
    ## --- With "regular 2D grids" ---

    chunk_grid <- RegularArrayGrid(c(120, 160), c(12, 5))

    block_grid <- RegularArrayGrid(refdim(chunk_grid), c(24, 15))
    expect_true(compute_grid_RAF(block_grid, chunk_grid) == 1)

    block_grid <- RegularArrayGrid(refdim(chunk_grid), c(24, 8))
    expect_true(compute_grid_RAF(block_grid, chunk_grid) == 1.5)

    block_grid <- RegularArrayGrid(refdim(chunk_grid), c(6, 15))
    expect_true(compute_grid_RAF(block_grid, chunk_grid) == 2)

    block_grid <- RegularArrayGrid(refdim(chunk_grid), c(6, 8))
    expect_true(compute_grid_RAF(block_grid, chunk_grid) == 3)

    block_grid <- RegularArrayGrid(refdim(chunk_grid), c(24, 16))
    expect_true(compute_grid_RAF(block_grid, chunk_grid) == 1.25)

    block_grid <- RegularArrayGrid(refdim(chunk_grid), c(24, 24))
    expect_true(compute_grid_RAF(block_grid, chunk_grid) == 1.15625)

    block_grid <- RegularArrayGrid(refdim(chunk_grid), c(25, 24))
    expect_true(compute_grid_RAF(block_grid, chunk_grid) == 1.61875)

    ## --- With "arbitrary 2D grids" ---

    block_tickmarks <- list(c(24L, 60L, 84L, 120L), c(50L, 115L, 160L))
    block_grid <- ArbitraryArrayGrid(block_tickmarks)
    expect_true(compute_grid_RAF(block_grid, chunk_grid) == 1)

    block_tickmarks <- list(c(24L, 59L, 84L, 120L), c(50L, 115L, 160L))
    block_grid <- ArbitraryArrayGrid(block_tickmarks)
    expect_true(compute_grid_RAF(block_grid, chunk_grid) == 1.1)

    block_tickmarks <- list(c(24L, 61L, 84L, 120L), c(50L, 115L, 160L))
    block_grid <- ArbitraryArrayGrid(block_tickmarks)
    expect_true(compute_grid_RAF(block_grid, chunk_grid) == 1.1)

    block_tickmarks <- list(c(24L, 61L, 84L, 120L), c(52L, 115L, 160L))
    block_grid <- ArbitraryArrayGrid(block_tickmarks)
    expect_true(compute_grid_RAF(block_grid, chunk_grid) == 1.134375)

    block_tickmarks <- list(c(24L, 61L, 84L, 120L), c(52L, 114L, 160L))
    block_grid <- ArbitraryArrayGrid(block_tickmarks)
    expect_true(compute_grid_RAF(block_grid, chunk_grid) == 1.16875)

    block_tickmarks <- list(c(20L, 61L, 84L, 120L), c(52L, 114L, 160L))
    block_grid <- ArbitraryArrayGrid(block_tickmarks)
    expect_true(compute_grid_RAF(block_grid, chunk_grid) == 1.275)

    ## --- With 3D grids ---

    chunk_grid <- RegularArrayGrid(c(120, 160, 33), c(12, 5, 11))

    block_grid <- RegularArrayGrid(refdim(chunk_grid), c(24, 15, 11))
    expect_true(compute_grid_RAF(block_grid, chunk_grid) == 1)

    block_grid <- RegularArrayGrid(refdim(chunk_grid), c(24, 15, 10))
    expect_true(compute_grid_RAF(block_grid, chunk_grid) == 2)
})

