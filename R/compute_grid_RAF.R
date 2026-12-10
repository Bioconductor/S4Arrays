### ===========================================================================
### compute_grid_RAF()
### ---------------------------------------------------------------------------
###


### Returns an integer vector with one element per chunk along the
### specified dimension.
.count_chunk_overlaps_along <- function(chunk_grid, block_grid, along)
{
    query <- PartitioningByWidth(get_spacings_along(chunk_grid, along))
    subject <- PartitioningByWidth(get_spacings_along(block_grid, along))
    countOverlaps(query, subject)
}

### The "coverage" of a given chunk is the number of blocks that it
### overlaps with. This reflects the number of times the chunk is going
### to be accessed during a pass on the block-processing grid.
### Note that, depending on the context, a "chunk accesses" will be
### a "read chunk" or "write chunk" operations.
### Returns an integer array of the same dimensions as 'chunk_grid' (i.e.
### with one 1 element per chunk in 'chunk_grid').
.count_chunk_overlaps_with_blocks <- function(chunk_grid, block_grid)
{
    stopifnot(is(chunk_grid, "ArrayGrid"),
              is(block_grid, "ArrayGrid"),
              identical(refdim(chunk_grid), refdim(block_grid)))
    ans <- .count_chunk_overlaps_along(chunk_grid, block_grid, 1L)
    ndim <- length(refdim(chunk_grid))
    if (ndim >= 2L) {
        for (along in 2:ndim) {
            coverage_along <-
                .count_chunk_overlaps_along(chunk_grid, block_grid, along)
            ans <- ans * rep(coverage_along, each=length(ans))
        }
    }
    array(ans, dim=dim(chunk_grid))
}

compute_grid_IOCAF <- function(block_grid, chunk_grid,
                               chunk_IO_costs=lengths(chunk_grid))
{
    if (!is(block_grid, "ArrayGrid"))
        stop(wmsg("'block_grid' must be an ArrayGrid object"))
    if (!is(chunk_grid, "ArrayGrid"))
        stop(wmsg("'chunk_grid' must be an ArrayGrid object"))
    if (!identical(refdim(block_grid), refdim(chunk_grid)))
        stop(wmsg("'block_grid' and 'chunk_grid' must be ArrayGrid ",
                  "objects defined on the same reference array, ",
                  "that is, 'refdim(block_grid)' and 'refdim(chunk_grid)' ",
                  "must be identical"))
    if (!(is.numeric(chunk_IO_costs) &&
          length(chunk_IO_costs) == length(chunk_grid)))
        stop(wmsg("'chunk_IO_costs' must be a numeric vector ",
                  "with one value per chunk in 'chunk_grid'"))

    IO_counts <- .count_chunk_overlaps_with_blocks(chunk_grid, block_grid)
    sum(IO_counts * chunk_IO_costs) / sum(chunk_IO_costs)
}

compute_grid_RAF <- function(block_grid, chunk_grid)
{
    compute_grid_IOCAF(block_grid, chunk_grid)
}

