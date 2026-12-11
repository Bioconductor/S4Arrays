### ===========================================================================
### compute_grid_RAF()
### ---------------------------------------------------------------------------
###


.check_input_grids <- function(block_grid, chunk_grid)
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
}


### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### compute_grid_RAF()
###

### 'chunk_spacings_along' and 'block_spacings_along' must be both integer
### vectors of positive widths.
### Returns an integer vector parallel to 'chunk_spacings_along'.
.count_1D_chunk_overlaps <- function(chunk_spacings_along, block_spacings_along)
{
    stopifnot(is.integer(chunk_spacings_along),
              is.integer(block_spacings_along))
    query <- PartitioningByWidth(chunk_spacings_along)
    subject <- PartitioningByWidth(block_spacings_along)
    countOverlaps(query, subject)
}

compute_grid_RAF <- function(block_grid, chunk_grid)
{
    .check_input_grids(block_grid, chunk_grid)
    ## Compute the RAF along each dimension.
    spacing_weighted_overlap_counts <- vapply(seq_along(dim(chunk_grid)),
        function(along) {
            ## Note that 'sum(chunk_spacings_along)' ==
            ## 'sum(block_spacings_along)' == 'refdim(chunk_grid)[[along]]'.
            chunk_spacings_along <- get_spacings_along(chunk_grid, along)
            block_spacings_along <- get_spacings_along(block_grid, along)
            counts_along <- .count_1D_chunk_overlaps(chunk_spacings_along,
                                                     block_spacings_along)
            ## Coerce 'chunk_spacings_along' to double to avoid integer
            ## overflow in sum().
            sum(counts_along * as.double(chunk_spacings_along))
        }, double(1))
    prod(spacing_weighted_overlap_counts / refdim(chunk_grid))
}


### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### compute_grid_IOAF()
###

### Returns an integer vector with one element per chunk along the
### specified dimension.
.count_chunk_touches_along <- function(block_grid, chunk_grid, along)
{
    .count_1D_chunk_overlaps(get_spacings_along(chunk_grid, along),
                             get_spacings_along(block_grid, along))
}

### The number of blocks that touch a given chunk reflects the number of
### times the chunk will be "accessed" during a pass on the block-processing
### grid. Note that, depending on the context, "chunk accesses" will be
### "read chunk" or "write chunk" operations.
### Returns an integer array of the same dimensions as 'chunk_grid' (i.e.
### with one element per chunk in 'chunk_grid').
.count_chunk_touches <- function(block_grid, chunk_grid)
{
    ans <- .count_chunk_touches_along(block_grid, chunk_grid, 1L)
    ndim <- length(refdim(chunk_grid))
    if (ndim >= 2L) {
        for (along in 2:ndim) {
            counts_along <-
                .count_chunk_touches_along(block_grid, chunk_grid, along)
            ans <- ans * rep(counts_along, each=length(ans))
        }
    }
    array(ans, dim=dim(chunk_grid))
}

### Returns the same thing as compute_grid_RAF() if 'chunk_IO_costs' is
### set to 'lengths(chunk_grid)' (the default).
compute_grid_IOAF <- function(block_grid, chunk_grid,
                              chunk_IO_costs=lengths(chunk_grid))
{
    .check_input_grids(block_grid, chunk_grid)
    if (!(is.numeric(chunk_IO_costs) &&
          length(chunk_IO_costs) == length(chunk_grid)))
        stop(wmsg("'chunk_IO_costs' must be a numeric vector ",
                  "with one value per chunk in 'chunk_grid'"))
    if (anyNA(chunk_IO_costs) || any(chunk_IO_costs < 0))
        stop(wmsg("'chunk_IO_costs' cannot contain NAs or negative values"))

    IO_counts <- .count_chunk_touches(block_grid, chunk_grid)
    ## Coerce 'chunk_IO_costs' to double to avoid integer overflows
    ## in the sum() calls below.
    chunk_IO_costs <- as.double(chunk_IO_costs)
    sum(IO_counts * chunk_IO_costs) / sum(chunk_IO_costs)
}

