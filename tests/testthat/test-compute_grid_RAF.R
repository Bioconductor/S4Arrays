
.test_compute_grid_RAF_and_IOAF <-
    function(block_grid, chunk_grid, expected)
{
    expect_equal(compute_grid_RAF(block_grid, chunk_grid), expected)
    expect_equal(compute_grid_IOAF(block_grid, chunk_grid), expected)
}

test_that("compute_grid_RAF() / compute_grid_IOAF(), no ragged chunks", {
    ## No ragged chunks i.e. all the chunks have the same size.
    chunk_grid <- RegularArrayGrid(c(120, 160), c(12, 5))

    ## --- Using regular block-processing grids ---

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

    ## --- Using arbitrary block-processing grids ---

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
})

test_that("compute_grid_RAF() / compute_grid_IOAF(), with ragged chunks", {
    chunk_grid <- RegularArrayGrid(c(40, 32), c(12, 7))  # has ragged chunks
    chunk_IO_costs <- rep(1000, length(chunk_grid))

    block_grid <- RegularArrayGrid(refdim(chunk_grid), c(24, 14))
    .test_compute_grid_RAF_and_IOAF(block_grid, chunk_grid, 1)
    ioaf <- compute_grid_IOAF(block_grid, chunk_grid, chunk_IO_costs)
    expect_equal(ioaf, 1)

    block_grid <- RegularArrayGrid(refdim(chunk_grid), c(19, 14))
    .test_compute_grid_RAF_and_IOAF(block_grid, chunk_grid, 1.4)
    ioaf <- compute_grid_IOAF(block_grid, chunk_grid, chunk_IO_costs)
    expect_equal(ioaf, 1.5)

    block_grid <- RegularArrayGrid(refdim(chunk_grid), c(19, 10))
    .test_compute_grid_RAF_and_IOAF(block_grid, chunk_grid, 2.1875)
    ioaf <- compute_grid_IOAF(block_grid, chunk_grid, chunk_IO_costs)
    expect_equal(ioaf, 2.4)
})

test_that("compute_grid_RAF() / compute_grid_IOAF(), 3D case", {
    chunk_grid3 <- RegularArrayGrid(c(120, 60, 33), c(12, 16, 10))

    block_grid <- RegularArrayGrid(refdim(chunk_grid3), c(24, 16, 20))
    .test_compute_grid_RAF_and_IOAF(block_grid, chunk_grid3, 1)

    block_grid <- RegularArrayGrid(refdim(chunk_grid3), c(24, 15, 20))
    .test_compute_grid_RAF_and_IOAF(block_grid, chunk_grid3, 1.8)

    block_grid <- RegularArrayGrid(c(120, 60, 34))
    expect_error(compute_grid_RAF(block_grid, chunk_grid3))
})

