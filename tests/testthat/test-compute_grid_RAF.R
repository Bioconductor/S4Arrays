
.test_compute_grid_RAF_and_IOAF <-
    function(block_grid, chunk_grid, expected)
{
    expect_equal(compute_grid_RAF(block_grid, chunk_grid), expected)
    expect_equal(compute_grid_IOAF(block_grid, chunk_grid), expected)
}

test_that("compute_grid_RAF(), compute_grid_IOAF()", {
    ## --- With "regular 2D grids" ---

    chunk_grid <- RegularArrayGrid(c(120, 160), c(12, 5))

    block_grid <- RegularArrayGrid(refdim(chunk_grid), c(24, 15))
    .test_compute_grid_RAF_and_IOAF(block_grid, chunk_grid, 1)

    block_grid <- RegularArrayGrid(refdim(chunk_grid), c(24, 8))
    .test_compute_grid_RAF_and_IOAF(block_grid, chunk_grid, 1.5)

    block_grid <- RegularArrayGrid(refdim(chunk_grid), c(6, 15))
    .test_compute_grid_RAF_and_IOAF(block_grid, chunk_grid, 2)

    block_grid <- RegularArrayGrid(refdim(chunk_grid), c(6, 8))
    .test_compute_grid_RAF_and_IOAF(block_grid, chunk_grid, 3)

    block_grid <- RegularArrayGrid(refdim(chunk_grid), c(24, 16))
    .test_compute_grid_RAF_and_IOAF(block_grid, chunk_grid, 1.25)

    block_grid <- RegularArrayGrid(refdim(chunk_grid), c(24, 24))
    .test_compute_grid_RAF_and_IOAF(block_grid, chunk_grid, 1.15625)

    block_grid <- RegularArrayGrid(refdim(chunk_grid), c(25, 24))
    .test_compute_grid_RAF_and_IOAF(block_grid, chunk_grid, 1.61875)

    ## --- With "arbitrary 2D grids" ---

    block_tickmarks <- list(c(24L, 60L, 84L, 120L), c(50L, 115L, 160L))
    block_grid <- ArbitraryArrayGrid(block_tickmarks)
    .test_compute_grid_RAF_and_IOAF(block_grid, chunk_grid, 1)

    block_tickmarks <- list(c(24L, 59L, 84L, 120L), c(50L, 115L, 160L))
    block_grid <- ArbitraryArrayGrid(block_tickmarks)
    .test_compute_grid_RAF_and_IOAF(block_grid, chunk_grid, 1.1)

    block_tickmarks <- list(c(24L, 61L, 84L, 120L), c(50L, 115L, 160L))
    block_grid <- ArbitraryArrayGrid(block_tickmarks)
    .test_compute_grid_RAF_and_IOAF(block_grid, chunk_grid, 1.1)

    block_tickmarks <- list(c(24L, 61L, 84L, 120L), c(52L, 115L, 160L))
    block_grid <- ArbitraryArrayGrid(block_tickmarks)
    .test_compute_grid_RAF_and_IOAF(block_grid, chunk_grid, 1.134375)

    block_tickmarks <- list(c(24L, 61L, 84L, 120L), c(52L, 114L, 160L))
    block_grid <- ArbitraryArrayGrid(block_tickmarks)
    .test_compute_grid_RAF_and_IOAF(block_grid, chunk_grid, 1.16875)

    block_tickmarks <- list(c(20L, 61L, 84L, 120L), c(52L, 114L, 160L))
    block_grid <- ArbitraryArrayGrid(block_tickmarks)
    .test_compute_grid_RAF_and_IOAF(block_grid, chunk_grid, 1.275)

    ## --- With 3D grids ---

    chunk_grid <- RegularArrayGrid(c(120, 160, 33), c(12, 5, 11))

    block_grid <- RegularArrayGrid(refdim(chunk_grid), c(24, 15, 11))
    .test_compute_grid_RAF_and_IOAF(block_grid, chunk_grid, 1)

    block_grid <- RegularArrayGrid(refdim(chunk_grid), c(24, 15, 10))
    .test_compute_grid_RAF_and_IOAF(block_grid, chunk_grid, 2)
})

