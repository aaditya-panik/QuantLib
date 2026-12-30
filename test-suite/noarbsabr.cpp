/* -*- mode: c++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*- */

/*
 Copyright (C) 2014 Peter Caspers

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
#include <ql/experimental/volatility/noarbsabrinterpolation.hpp>
#include <ql/termstructures/volatility/sabrsmilesection.hpp>
#include <ql/experimental/volatility/noarbsabrsmilesection.hpp>

using namespace QuantLib;
using namespace boost::unit_test_framework;

BOOST_FIXTURE_TEST_SUITE(QuantLibTests, TopLevelFixture)

BOOST_AUTO_TEST_SUITE(NoArbSabrTests)

void checkD0(const Real sigmaI, const Real beta, const Real rho, const Real nu,
             const Real tau, const unsigned int absorptions) {

    Real forward = 0.03; // does not matter in the end
    Real alpha = sigmaI / std::pow(forward, beta - 1.0);

    QuantLib::detail::D0Interpolator d(forward, tau, alpha, beta, nu, rho);

    if (std::fabs(d() * QuantLib::detail::NoArbSabrModel::nsim - (Real)absorptions) > 0.1)
        BOOST_ERROR("failed to reproduce number of absorptions at sigmaI="
                    << sigmaI << ", beta=" << beta << ", rho=" << rho << ", nu="
                    << nu << " tau=" << tau << ": D0Interpolator says "
                    << d() * QuantLib::detail::NoArbSabrModel::nsim
                    << " while the reference value is " << absorptions);
}


BOOST_AUTO_TEST_CASE(testAbsorptionMatrix) {

    BOOST_TEST_MESSAGE("Testing no-arbitrage Sabr absorption matrix...");

    // check some points explicitly against the external file's contents

    // sigmaI, beta, rho, nu, tau, absorptions
    checkD0(1,0.01,0.75,0.1,0.25,60342); // upper left corner
    checkD0(0.8,0.01,0.75,0.1,0.25,12148);
    checkD0(0.05,0.01,0.75,0.1,0.25,0);
    checkD0(1,0.01,0.75,0.1,10.0,1890509);
    checkD0(0.8,0.01,0.75,0.1,10.0,1740233);
    checkD0(0.05,0.01,0.75,0.1,10.0,0);
    checkD0(1,0.01,0.75,0.1,30.0,2174176);
    checkD0(0.8,0.01,0.75,0.1,30.0,2090672);
    checkD0(0.05,0.01,0.75,0.1,30.0,31);
    checkD0(0.35,0.10,-0.75,0.1,0.25,0);
    checkD0(0.35,0.10,-0.75,0.1,14.75,1087841);
    checkD0(0.35,0.10,-0.75,0.1,30.0,1406569);
    checkD0(0.24,0.90,0.50,0.8,1.25,27);
    checkD0(0.24,0.90,0.50,0.8,25.75,167541);
    checkD0(0.05,0.90,-0.75,0.8,2.0,17);
    checkD0(0.05,0.90,-0.75,0.8,30.0,42100); // lower right corner

}

BOOST_AUTO_TEST_CASE(testConsistencyWithHagan) {

    BOOST_TEST_MESSAGE("Testing consistency of noarb-sabr with Hagan et al (2002)");

    // parameters taken from Doust's paper, figure 3

    Real tau = 1.0;
    Real beta = 0.5;
    Real alpha = 0.026;
    Real rho = -0.1;
    Real nu = 0.4;
    Real f = 0.0488;

    SabrSmileSection sabr(tau, f, {alpha, beta, nu, rho});
    NoArbSabrSmileSection noarbsabr(tau, f, {alpha, beta, nu, rho});

    Real absProb=noarbsabr.model()->absorptionProbability();
    if( absProb > 1E-10 || absProb < 0.0 )
        BOOST_ERROR("absorption probability should be close to zero, but is " << absProb);

    Real strike = 0.0001;
    while (strike < 0.15) {
        // test vanilla prices
        Real sabrPrice = sabr.optionPrice(strike);
        Real noarbsabrPrice = noarbsabr.optionPrice(strike);
        if (std::fabs(sabrPrice - noarbsabrPrice) > 1e-5)
            BOOST_ERROR("incosistent Hagan price ("
                        << sabrPrice << ") and noarb-sabr price ("
                        << noarbsabrPrice << ") at strike " << strike);
        // test digitals
        Real sabrDigital = sabr.digitalOptionPrice(strike);
        Real noarbsabrDigital = noarbsabr.digitalOptionPrice(strike);
        if (std::fabs(sabrDigital - noarbsabrDigital) > 1e-3)
            BOOST_ERROR("incosistent Hagan digital ("
                        << sabrDigital << ") and noarb-sabr digital ("
                        << noarbsabrDigital << ") at strike " << strike);
        // test density
        Real sabrDensity = sabr.density(strike);
        Real noarbsabrDensity = noarbsabr.density(strike);
        if (std::fabs(sabrDensity - noarbsabrDensity) > 1e-0)
            BOOST_ERROR("incosistent Hagan density ("
                        << sabrDensity << ") and noarb-sabr density ("
                        << noarbsabrDensity << ") at strike " << strike);
        strike += 0.0001;
    }

}

BOOST_AUTO_TEST_CASE(testNormalVegaWeights) {
    BOOST_TEST_MESSAGE("Testing normal vega weights for no-arbitrage SABR interpolation...");

    const Real forward = 0.03;
    const std::vector<Real> strikes = {0.01, 0.02, 0.025, 0.03, 0.035, 0.04, 0.05};
    const std::vector<Real> vols = {0.0095, 0.0085, 0.0082, 0.0080, 0.0081, 0.0083, 0.0090};
    const std::vector<Real> expected = {
        0.108551, 0.147234, 0.162919, 0.169090, 0.162769, 0.146244, 0.103193};

    using Iterator = std::vector<Real>::const_iterator;
    QuantLib::detail::XABRInterpolationImpl<Iterator, Iterator, QuantLib::detail::NoArbSabrSpecs>
        fit(strikes.begin(), strikes.end(), vols.begin(), 5.0, forward,
            {0.05, 0.5, 0.4, 0.0}, {true, true, true, true},
            true, {}, {}, 0.002, false, 50, {}, Normal);
    fit.update();
    const auto& weights = fit.weights_;
    BOOST_REQUIRE_EQUAL(weights.size(), expected.size());
    for (Size i = 0; i < weights.size(); ++i)
        QL_CHECK_SMALL(weights[i] - expected[i], 1e-6);
}

BOOST_AUTO_TEST_CASE(testLognormalVegaWeights) {
    BOOST_TEST_MESSAGE("Testing lognormal vega weights for no-arbitrage SABR interpolation...");

    const Real forward = 0.03;
    const std::vector<Real> strikes = {0.01, 0.02, 0.025, 0.03, 0.035, 0.04, 0.05};
    const std::vector<Real> vols = {0.32, 0.30, 0.27, 0.25, 0.26, 0.28, 0.29};
    const std::vector<Real> expected = {
        0.030342, 0.117079, 0.151742, 0.175114, 0.182031, 0.180148, 0.163543};

    NoArbSabrInterpolation fit(
        strikes.begin(), strikes.end(), vols.begin(), 5.0, forward,
        0.05, 0.5, 0.4, 0.0, true, true, true, true, true);
    fit.update();
    const auto& weights = fit.interpolationWeights();
    BOOST_REQUIRE_EQUAL(weights.size(), expected.size());
    for (Size i = 0; i < weights.size(); ++i)
        QL_CHECK_SMALL(weights[i] - expected[i], 1e-6);
}

BOOST_AUTO_TEST_CASE(testFourArgumentWeight) {
    BOOST_TEST_MESSAGE("Testing the four-argument no-arbitrage SABR weight...");

    const Real strike = 0.025, forward = 0.03, stdDev = 0.27 * std::sqrt(5.0);
    QL_DEPRECATED_DISABLE_WARNING
    const Real weight = QuantLib::detail::NoArbSabrSpecs().weight(strike, forward, stdDev, {});
    QL_DEPRECATED_ENABLE_WARNING
    BOOST_CHECK_EQUAL(weight, blackFormulaStdDevDerivative(strike, forward, stdDev, 1.0));
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE_END()
