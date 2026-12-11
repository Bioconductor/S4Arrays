\name{compute_grid_RAF}

\alias{compute_grid_RAF}
\alias{compute_grid_IOAF}

\title{Interaction between block-processing grid and physical chunks}

\description{
In the context of block processing of an on-disk array-like dataset,
a \emph{block-processing grid} is used to define the blocks of data to
walk on.

When the on-disk dataset is stored in a format that uses physical
chunks (e.g. HDF5 or Zarr), the block-processing grid needs to be
chosen carefully to be "as compatible as possible" with the geometry
of the physical chunks. More precisely, it needs to avoid (or minimize)
redundant reads.

We define the \emph{Read Amplification Factor} (RAF) of a block-processing
grid relative to the underlying grid of physical chunks, a metric that
reflects the amount of redundant reading.
}

\usage{
## Computes the Read Amplification Factor:
compute_grid_RAF(block_grid, chunk_grid)

## Computes the IO Cost Amplification Factor:
compute_grid_IOAF(block_grid, chunk_grid,
                  chunk_IO_costs=lengths(chunk_grid))
}

\arguments{
  \item{block_grid, chunk_grid}{
    Two \link{ArrayGrid} objects defined on the same reference array.
    \code{block_grid} represents the block-processing grid and
    \code{chunk_grid} the underlying grid of physical chunks of
    the on-disk dataset.
  }
  \item{chunk_IO_costs}{
    \code{compute_grid_IOAF()} is a refinement over \code{compute_grid_RAF()}
    that takes into account the cost of reading a chunk into memory.
    By default, this cost is considered to be the "length" of the chunk,
    that is, the number of array elements in it.
    This can be modified by passing a vector of costs via the
    \code{chunk_IO_costs} argument. This must be a numeric vector
    with one value per chunk in \code{chunk_grid}. The values cannot
    be \code{NA}s or negative.

    Note that multiplying the vector of costs by a constant doesn't change
    the result of \code{compute_grid_IOAF()}.

    Also note that, when using the default costs, \code{compute_grid_IOAF()}
    is the same as \code{compute_grid_RAF()}.
  }
}

\details{
  \itemize{
    \item \emph{Block-processing grid}:
      Block-processing of an on-disk array-like dataset is based on two
      principles:
      \enumerate{
        \item only load in memory (and process) one block of data at a time;
        \item let go the memory used by the current block before moving to
              the next block.
      }
      The size and geometry of the blocks of data involved in this process
      are determined by a grid that we put (virtually) on top of dataset.
      We call this grid the \emph{block-processing grid} and we call a
      full walk on that grid \emph{one pass on the block-processing grid}.
      Note that some computations require more than one pass on the
      block-processing grid.

    \item \emph{Physical chunks}:
      When the on-disk dataset is stored in a format that uses physical
      chunks (e.g. HDF5 or Zarr), a chunk is typically loaded in full each
      time any block steps on it. Note that, even though HDF5 uses a chunk
      cache (and Zarr may use one too), this model assumes no chunk cache,
      so every overlapping block triggers a fresh chunk read.

      A "good" block-processing grid needs to be chosen in a way that avoids
      (or minimizes) redundant reads. For example this is achieved when the
      blocks match the physical chunks (i.e. one block per chunk). This
      guarantees that each physical chunk is read only once during a pass
      on the grid (no redundant reads). This is also achieved when each
      block contains \emph{a whole number} of chunks.

    \item \emph{Optimal block-processing grid}:
      A block-processing grid is considered optimal relative to a given
      chunk geometry if it generates no redundant reads. For example, this
      is achieved if each physical chunk is fully contained in a block, or,
      said otherwise, when the borders between blocks align with the borders
      between chunks. A real-world analogy is to think of the blocks as
      states and chunks as counties. This is optimal because the borders
      between states (the blocks) also define borders between adjacent
      counties situated on each side of the stateline (the chunks).

      As soon as (at least) one physical chunk overlaps with more than
      one block, the grid is no longer optimal, because that chunk is
      going to be loaded more than once (on time per each block that
      the chunk overlaps) during a pass on the block-processing grid.

      Next we introduce a metric that measures how "bad" an arbitrary
      block-processing grid is, that is, how far it is from being optimal.

    \item \emph{Read Amplification Factor}:
      The \emph{Read Amplification Factor} (RAF) of a block-processing grid
      is the amount of redundant reading that will occur during a pass on
      the block-processing grid. It's defined as follows:

      During a pass on the block-processing grid, a given array element in
      the on-disk dataset is going to be read each time the chunk containing
      it is read (chunks are always read in full). The RAF is the number of
      times any given array element is going to be read averaged over all
      the array elements.

      For example an RAF of 2.5 means that each array element is going
      to be read 2.5 times (in average) during a pass on the block-processing
      grid.

      Note that the RAF is always >= 1, with 1 indicating an optimal grid.
  }
}

\value{
  \code{compute_grid_RAF()} and \code{compute_grid_IOAF()} both return
  a single numeric value. This is the Read Amplification Factor for
  \code{compute_grid_RAF()} and the IO Cost Amplification Factor for
  \code{compute_grid_IOAF()}.

  Under "normal circumstances" (i.e. when \code{chunk_grid} has no
  empty chunks and not all costs in \code{chunk_IO_costs} are zeros),
  this value is always >= 1.
}

\seealso{
  \itemize{
    \item \link{ArrayGrid} objects.

    \item \code{\link[DelayedArray]{defaultAutoGrid}} and family in
          the \pkg{DelayedArray} package to create automatic grids
          to use for block processing of array-like objects.

    \item \code{\link[DelayedArray]{blockApply}} and family in
          the \pkg{DelayedArray} package for convenient block
          processing of an array-like object.
  }
}

\examples{
chunk_grid <- RegularArrayGrid(c(120, 160), c(12, 5))

block_grid <- RegularArrayGrid(refdim(chunk_grid), c(24, 15))
compute_grid_RAF(block_grid, chunk_grid)  # optimal block-processing grid

## Block-processing grid with vertical borders between blocks that
## don't align with the vertical borders between chunks:
block_grid <- RegularArrayGrid(refdim(chunk_grid), c(24, 8))
compute_grid_RAF(block_grid, chunk_grid)  # not so good!

## The bigger the blocks, the less redundant reads:
block_grid <- RegularArrayGrid(refdim(chunk_grid), c(24, 16))
compute_grid_RAF(block_grid, chunk_grid)  # slightly better

block_grid <- RegularArrayGrid(refdim(chunk_grid), c(24, 24))
compute_grid_RAF(block_grid, chunk_grid)  # even better

## The situation will degrade if the horizontal borders between blocks
## also don't align with the horizontal borders between chunks:
block_grid <- RegularArrayGrid(refdim(chunk_grid), c(25, 24))
compute_grid_RAF(block_grid, chunk_grid)
}
\keyword{array}
\keyword{utilities}
