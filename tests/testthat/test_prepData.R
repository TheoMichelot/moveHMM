
context("prepData")

test_that("Exception is thrown", {
    x <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10)
    y <- c(1, 1, 1, 2, 2, 2, 1, 1, 1, 2)
    z <- c(1, 1, 1, 2, 2, 2, 1, 1, 1, 2)

    trackData <- data.frame(x)
    expect_error(prepData(trackData))

    trackData <- data.frame(x, z)
    expect_error(prepData(trackData))

    trackData <- data.frame(x, y)
    expect_error(prepData(trackData),  NA)
})

test_that("The right slots are defined", {
    x <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10)
    y <- c(1, 1, 1, 2, 2, 2, 1, 1, 1, 2)
    trackData <- data.frame(x, y)
    data <- prepData(trackData)

    expect_true(!is.null(data$ID))
    expect_true(!is.null(data$x))
    expect_true(!is.null(data$y))
    expect_true(!is.null(data$step))
    expect_true(!is.null(data$angle))
})

test_that("The returned object is of the correct class", {
    x <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10)
    y <- c(1, 1, 1, 2, 2, 2, 1, 1, 1, 2)
    trackData <- data.frame(x, y)
    data <- prepData(trackData)

    expect_equal(class(data), c("moveData", "data.frame"))
})

test_that("Missing covariates are filled within each track", {
    tracks <- data.frame(ID=rep(c("A", "B"), each=4), x=1:8, y=1:8,
                         temp=c(NA, 2, NA, 4, NA, NA, 7, NA),
                         habitat=factor(c(rep("forest", 4), NA, "lake", NA, "lake")))

    expect_warning(data <- prepData(tracks, type="UTM"), "missing covariate")
    expect_equal(data$temp, c(2, 2, 2, 4, 7, 7, 7, 7))
    expect_equal(data$habitat, factor(rep(c("forest", "lake"), each=4)))

    tracks$temp[tracks$ID=="B"] <- NA
    expect_error(suppressWarnings(prepData(tracks, type="UTM")), "temp.*B")
})
