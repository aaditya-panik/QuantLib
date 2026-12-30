/* -*- mode: c++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*- */

/*
 Copyright (C) 2022 Skandinaviska Enskilda Banken AB (publ)

 This file is part of QuantLib, a free-software/open-source library
 for financial quantitative analysts and developers - http://quantlib.org/

 QuantLib is free software: you can redistribute it and/or modify it
 under the terms of the QuantLib license.  You should have received a
 copy of the license along with this program; if not, please email
 <quantlib-dev@lists.sf.net>. The license is also available online at
 <https://www.quantlib.org/license.shtml>.

 This program is distributed in the hope that it will be useful, but WITHOUT
 ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
 FOR A PARTICULAR PURPOSE.  See the license for more details.
*/

#include "toplevelfixture.hpp"
#include "utilities.hpp"
#include <ql/experimental/volatility/sviinterpolation.hpp>
#include <ql/experimental/volatility/svismilesection.hpp>

using namespace QuantLib;
using namespace boost::unit_test_framework;

BOOST_FIXTURE_TEST_SUITE(QuantLibTests, TopLevelFixture)

BOOST_AUTO_TEST_SUITE(SviVolatilityTests)

BOOST_AUTO_TEST_CASE(testSviSmileSection) {

    BOOST_TEST_MESSAGE("Testing SviSmileSection construction...");

    Date today = Settings::instance().evaluationDate();

    // Test time based constructor
    Time tte = 11.0 / 365;
    Real forward = 123.45;
    Real a = -0.0666;
    Real b = 0.229;
    Real sigma = 0.337;
    Real rho = 0.439;
    Real m = 0.193;
    std::vector<Real> sviParameters = {a, b, sigma, rho, m};
    // Compute the strike that yields x (log-moneyness) equal to m,
    // this simplifies the variance expression to a+b*sigma so we can test the correctness
    // against the input parameters
    Real strike = forward * std::exp(m);
    ext::shared_ptr<SviSmileSection> time_section;

    BOOST_CHECK_NO_THROW(time_section =
                             ext::make_shared<SviSmileSection>(tte, forward, sviParameters));
    BOOST_CHECK_EQUAL(time_section->atmLevel(), forward);
    QL_CHECK_CLOSE(time_section->variance(strike), a + b * sigma, 1E-10);

    // Test date based constructor
    Date date = today + Period(11, Days);
    ext::shared_ptr<SviSmileSection> date_section;

    BOOST_CHECK_NO_THROW(date_section =
                             ext::make_shared<SviSmileSection>(date, forward, sviParameters));

    BOOST_CHECK_EQUAL(date_section->atmLevel(), forward);
    QL_CHECK_CLOSE(date_section->variance(strike), a + b * sigma, 1E-10);
}

BOOST_AUTO_TEST_CASE(testNormalVegaWeights) {
    BOOST_TEST_MESSAGE("Testing normal vega weights for SVI interpolation...");

    const Real forward = 0.03;
    const std::vector<Real> strikes = {0.01, 0.02, 0.025, 0.03, 0.035, 0.04, 0.05};
    const std::vector<Real> vols = {0.0095, 0.0085, 0.0082, 0.0080, 0.0081, 0.0083, 0.0090};
    const std::vector<Real> expected = {
        0.108551, 0.147234, 0.162919, 0.169090, 0.162769, 0.146244, 0.103193};

    using Iterator = std::vector<Real>::const_iterator;
    QuantLib::detail::XABRInterpolationImpl<Iterator, Iterator, QuantLib::detail::SviSpecs>
        fit(strikes.begin(), strikes.end(), vols.begin(), 5.0, forward,
            {0.04, 0.1, 0.1, 0.0, 0.0}, {true, true, true, true, true},
            true, {}, {}, 0.002, false, 50, {}, Normal);
    fit.update();
    const auto& weights = fit.weights_;
    BOOST_REQUIRE_EQUAL(weights.size(), expected.size());
    for (Size i = 0; i < weights.size(); ++i)
        QL_CHECK_SMALL(weights[i] - expected[i], 1e-6);
}

BOOST_AUTO_TEST_CASE(testLognormalVegaWeights) {
    BOOST_TEST_MESSAGE("Testing lognormal vega weights for SVI interpolation...");

    const Real forward = 0.03;
    const std::vector<Real> strikes = {0.01, 0.02, 0.025, 0.03, 0.035, 0.04, 0.05};
    const std::vector<Real> vols = {0.32, 0.30, 0.27, 0.25, 0.26, 0.28, 0.29};
    const std::vector<Real> expected = {
        0.030342, 0.117079, 0.151742, 0.175114, 0.182031, 0.180148, 0.163543};

    SviInterpolation fit(
        strikes.begin(), strikes.end(), vols.begin(), 5.0, forward,
        0.04, 0.1, 0.1, 0.0, 0.0, true, true, true, true, true, true);
    fit.update();
    const auto& weights = fit.interpolationWeights();
    BOOST_REQUIRE_EQUAL(weights.size(), expected.size());
    for (Size i = 0; i < weights.size(); ++i)
        QL_CHECK_SMALL(weights[i] - expected[i], 1e-6);
}

BOOST_AUTO_TEST_CASE(testFourArgumentWeight) {
    BOOST_TEST_MESSAGE("Testing the four-argument SVI weight...");

    const Real strike = 0.025, forward = 0.03, stdDev = 0.27 * std::sqrt(5.0);
    QL_DEPRECATED_DISABLE_WARNING
    const Real weight = QuantLib::detail::SviSpecs().weight(strike, forward, stdDev, {});
    QL_DEPRECATED_ENABLE_WARNING
    BOOST_CHECK_EQUAL(weight, blackFormulaStdDevDerivative(strike, forward, stdDev, 1.0));
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE_END()
