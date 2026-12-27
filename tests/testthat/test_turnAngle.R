
context("turnAngle")

test_that("expected values",  {
    a <- c(0, 0)
    b <- c(0, 1)
    c <- c(1, 1)
    d <- c(0, 2)
    expect_equal(turnAngle(a, b, c, FALSE), -pi/2)
    expect_equal(turnAngle(a, b, a, FALSE), pi)
    expect_equal(turnAngle(a, b, d, FALSE), 0)
})

test_that("longitude/latitude turns use both headings at the middle point", {
    mid <- c(0, 65)
    west <- as.numeric(geosphere::destPoint(mid, -90, 50000))
    east <- as.numeric(geosphere::destPoint(mid, 90, 50000))
    north <- c(0, 66)

    expect_equal(turnAngle(west, mid, east, TRUE), 0)
    expect_equal(turnAngle(west, mid, north, TRUE), pi/2)
    expect_equal(turnAngle(north, mid, west, TRUE), -pi/2)
    expect_equal(turnAngle(west, mid, west, TRUE), pi)
})
