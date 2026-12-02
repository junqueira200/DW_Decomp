// Model 2 as a MILP (MathOpt + Gurobi). See Model2MILP.h.
//
// Stops s = 0, ..., numStops - 1; item i is in the vehicle at the stops s <= pos_i.
// Per stop s and item i on board:
//   x, y, z (integer start), o[NoRotation], o[RotationZ] (binary, sum = 1),
//   L = sum_o len_o o_o, W = sum_o wid_o o_o, H = Dz   (linear: no if-then needed)
// Per stop and ordered pair (i, j), dimension d:
//   b[i][j][d] = 1  <=>  end_j(d) <= start_i(d)   (two indicator constraints, = 1 and = 0)
//   CP relative directions: RightY = b[i][j][y], LeftY = b[j][i][y], InFrontX = b[i][j][x],
//   BehindX = b[j][i][x], AboveZ = b[i][j][z], BelowZ = b[j][i][z].
// Overlap lengths xo, yo, zo <= min(end_i - start_j, end_j - start_i, size_i, size_j) and
// overlap areas a <= xo * yo (non-convex quadratic). The areas are only used as "supported
// area >= limit", so upper bounds are exact.
// linearProducts: a <= xo * yo is linear. The coordinates are integers, so the true overlap
// is an integer; one of the two lengths (the one with fewer bits) is made integer through
// its binary expansion yo = sum_k 2^k beta_k (the largest feasible value is still the true
// overlap) and xo * yo = sum_k 2^k (xo * beta_k) with w_k <= xo, w_k <= max(xo) * beta_k
// (only upper bounds are needed). Pure MILP: no NonConvex.

#include "Model2MILP.h"

#include "AxleWeights.h"
#include "Constants.h"
#include "InputOutput.h"

#include "ortools/math_opt/io/lp_converter.h"

#include <bit>
#include <cmath>
#include <cstdio>
#include <format>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <tuple>

namespace Model2MILP_NS
{
using namespace ContainerLoading::Model;
using AxleWeightsNS::semiTrailer;
using math_opt::LinearExpression;
using math_opt::Variable;
using ParseInputNS::input;

namespace
{
const std::vector<Orientation> Orientations = {NoRotation, RotationZ};

// Overlap length variables of the unordered pair (i, j) at stop s in dimension d, created once.
std::map<std::tuple<int, int, int, int>, Variable> *overlapCache = nullptr;
// Binary expansion (bits, 2^k weights) of an overlap length variable, created once.
std::map<int64_t, std::vector<Variable>> *bitsCache = nullptr;

const std::vector<Variable> &BinaryExpansion(math_opt::Model &model, Variable ov)
{
    if(auto it = bitsCache->find(ov.id()); it != bitsCache->end())
        return it->second;
    const int maxSize = (int)std::lround(ov.upper_bound());
    const int numBits = std::max(1, (int)std::bit_width((unsigned)maxSize));
    std::vector<Variable> bits;
    LinearExpression      sum;
    for(int k = 0; k < numBits; ++k)
    {
        bits.push_back(model.AddBinaryVariable(std::format("{}_b{}", ov.name(), k)));
        sum += (double)(1 << k) * bits.back();
    }
    model.AddLinearConstraint(ov == sum, std::string(ov.name()) + "_bin");
    return bitsCache->emplace(ov.id(), std::move(bits)).first->second;
}
} // namespace

Model2MILP::Model2MILP(const Container           &container,
                       const std::vector<Cuboid> &items,
                       double                     supportArea,
                       double                     supportAreaLeft,
                       bool                       linearProducts)
    : mContainer(container), mItems(items), mSupportArea(supportArea),
      mSupportAreaLeft(supportAreaLeft), mLinearProducts(linearProducts)
{
    n = mItems.size();
    for(auto &item : mItems)
    {
        item.pos -= 1;
        numStops = std::max(numStops, item.pos + 1);
    }

    vetOfStops.assign(numStops, {});
    for(int s = 0; s < numStops; ++s)
        for(int i = 0; i < (int)n; ++i)
            if(OnBoard(s, i))
                vetOfStops[s].push_back(i);

    BuildModel();
}

void Model2MILP::BuildModel()
{
    std::map<std::tuple<int, int, int, int>, Variable> cache;
    std::map<int64_t, std::vector<Variable>>           bits;
    overlapCache = &cache;
    bitsCache    = &bits;

    CreateVariables();
    CreateNoOverlap();

    if(input.fragility || input.support)
        CreateSupport();
    if(input.lifo)
        CreateLifo();
    if(input.axleWights)
        CreateAxleWeights();
    if(input.balancedLoading)
        CreateBalancedLoading();
    if(input.compactness)
        CreateCompactness();

    AddObjective();
    overlapCache = nullptr;
    bitsCache    = nullptr;
}

Variable Model2MILP::Rel(int s, int i, int j, int dir) const
{
    auto b = [&](int a, int c, int d) { return *mBefore[s][((size_t)a * n + c) * 3 + d]; };
    switch(dir)
    {
    case RightY:
        return b(i, j, AxisY);
    case LeftY:
        return b(j, i, AxisY);
    case InFrontX:
        return b(i, j, AxisX);
    case BehindX:
        return b(j, i, AxisX);
    case AboveZ:
        return b(i, j, AxisZ);
    case BelowZ:
        return b(j, i, AxisZ);
    default:
        throw std::runtime_error("Model2MILP::Rel: invalid direction");
    }
}

LinearExpression Model2MILP::SupportOr0(int s, int i, int j) const
{
    if(mSupport.empty() || !mSupport[s][(size_t)i * n + j])
        return LinearExpression();
    return *mSupport[s][(size_t)i * n + j];
}

void Model2MILP::CreateVariables()
{
    mVars.assign(numStops, std::vector<std::optional<ItemVars>>(n));

    for(int s = 0; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])
        {
            const Cuboid     &item = mItems[i];
            const std::string sfx = std::format("_{}_{}", s, i);

            ItemVars v{mModel.AddIntegerVariable(0, mContainer.Dx, "x" + sfx),
                       mModel.AddIntegerVariable(0, mContainer.Dy, "y" + sfx),
                       mModel.AddIntegerVariable(0, mContainer.Dz, "z" + sfx),
                       {}, {}, {}, {}};

            LinearExpression sumO;
            for(size_t o = 0; o < Orientations.size(); ++o)
            {
                const bool allowed = o == 0 || item.EnableHorizontalRotation;
                Variable   ov = mModel.AddVariable(0, allowed ? 1 : 0, true,
                                                   std::format("o{}{}", o, sfx));
                auto [len, wid, hei] = item.DetermineDimensions(Orientations[o]);
                v.L += len * ov;
                v.W += wid * ov;
                v.H += hei * ov;
                sumO += ov;
                v.o.push_back(ov);
            }
            mModel.AddLinearConstraint(sumO == 1, "orient" + sfx);

            // Inside the container
            mModel.AddLinearConstraint(v.x + v.L <= mContainer.Dx, "contX" + sfx);
            mModel.AddLinearConstraint(v.y + v.W <= mContainer.Dy, "contY" + sfx);
            mModel.AddLinearConstraint(v.z + v.H <= mContainer.Dz, "contZ" + sfx);

            mVars[s][i].emplace(std::move(v));
        }
    }
}

namespace
{
LinearExpression Start(const auto &v, int d) { return d == AxisX ? v.x : d == AxisY ? v.y : v.z; }
LinearExpression Size(const auto &v, int d) { return d == AxisX ? v.L : d == AxisY ? v.W : v.H; }
} // namespace

/// b[i][j][d] = 1 <=> end_j(d) <= start_i(d); at least one separation per pair.
void Model2MILP::CreateNoOverlap()
{
    mBefore.assign(numStops, std::vector<std::optional<Variable>>(n * n * 3));

    for(int s = 0; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])
        {
            for(int j : vetOfStops[s])
            {
                if(i == j)
                    continue;
                const ItemVars &vi = *mVars[s][i];
                const ItemVars &vj = *mVars[s][j];

                for(int d = 0; d < 3; ++d)
                {
                    const std::string name = std::format("b{}_{}_{}_{}", d, s, i, j);
                    Variable          b = mModel.AddBinaryVariable(name);
                    mBefore[s][((size_t)i * n + j) * 3 + d] = b;

                    // b = 1 -> end_j <= start_i ; b = 0 -> start_i + 1 <= end_j
                    mModel.AddIndicatorConstraint(b, Start(vj, d) + Size(vj, d) - Start(vi, d) <= 0,
                                                  false, name + "_1");
                    mModel.AddIndicatorConstraint(b, Start(vi, d) - Start(vj, d) - Size(vj, d) <= -1,
                                                  true, name + "_0");
                }
            }
        }

        for(int i : vetOfStops[s])
        {
            for(int j : vetOfStops[s])
            {
                if(j <= i)
                    continue;
                LinearExpression sep;
                for(int d = 0; d < 3; ++d)
                {
                    const Variable bij = *mBefore[s][((size_t)i * n + j) * 3 + d];
                    const Variable bji = *mBefore[s][((size_t)j * n + i) * 3 + d];
                    sep += bij + bji;
                    mModel.AddLinearConstraint(bij + bji <= 1);
                }
                mModel.AddLinearConstraint(sep >= 1, std::format("noOverlap_{}_{}_{}", s, i, j));
            }
        }
    }
}

namespace
{
// Overlap length of items i and j (i < j) in dimension d at stop s (<= the true overlap).
// bij = 1 <=> end_j <= start_i, bji = 1 <=> end_i <= start_j (separated in d -> ov = 0).
Variable OverlapLength(math_opt::Model &model, int s, int i, int j, int d, const auto &vi,
                       const auto &vj, int maxSize, Variable bij, Variable bji)
{
    auto key = std::make_tuple(s, i, j, d);
    if(auto it = overlapCache->find(key); it != overlapCache->end())
        return it->second;

    const std::string name = std::format("ovl{}_{}_{}_{}", d, s, i, j);
    Variable ov = model.AddContinuousVariable(0, maxSize, name);
    // The bounds end - start are negative if separated: only when not separated.
    model.AddIndicatorConstraint(bji, ov <= Start(vi, d) + Size(vi, d) - Start(vj, d), true,
                                 name + "_ij");
    model.AddIndicatorConstraint(bij, ov <= Start(vj, d) + Size(vj, d) - Start(vi, d), true,
                                 name + "_ji");
    model.AddIndicatorConstraint(bij, ov <= 0, false, name + "_sep0");
    model.AddIndicatorConstraint(bji, ov <= 0, false, name + "_sep1");
    model.AddLinearConstraint(ov <= Size(vi, d));
    model.AddLinearConstraint(ov <= Size(vj, d));
    overlapCache->emplace(key, ov);
    return ov;
}

int MaxSize(const Cuboid &item, int d)
{
    if(d == AxisZ)
        return item.Dz;
    return item.EnableHorizontalRotation ? std::max(item.Dx, item.Dy) : (d == AxisX ? item.Dx : item.Dy);
}
} // namespace

/// u <= a * b. Quadratic (non-convex), or linear: b' = the length with fewer bits, made
/// integer by its binary expansion, u <= sum_k 2^k w_k, w_k <= a', w_k <= max(a') * beta_k.
void Model2MILP::AddAreaUpper(Variable u, Variable a, Variable b, const std::string &name)
{
    if(!mLinearProducts)
    {
        mModel.AddQuadraticConstraint(u - a * b <= 0, name);
        return;
    }
    if(a.upper_bound() < b.upper_bound())
        std::swap(a, b);                      // expand b (smaller range: fewer bits)
    const std::vector<Variable> &bits = BinaryExpansion(mModel, b);
    const double                 aMax = a.upper_bound();
    LinearExpression             prod;
    for(size_t k = 0; k < bits.size(); ++k)
    {
        Variable w = mModel.AddContinuousVariable(0, aMax, std::format("{}_w{}", name, k));
        mModel.AddLinearConstraint(w <= a);
        mModel.AddLinearConstraint(w <= aMax * bits[k]);
        prod += (double)(1 << k) * w;
    }
    mModel.AddLinearConstraint(u <= prod, name);
}

/// Support: sup[i][j] = 1 <=> item i is on top of item j (adjacent in z and overlap in xy).
/// Fragility: a non-fragile item cannot be on a fragile one. Supported area of i >= limit if
/// i is not on the floor.
void Model2MILP::CreateSupport()
{
    mSupport.assign(numStops, std::vector<std::optional<Variable>>(n * n));

    for(int s = 0; s < numStops; ++s)
    {
        // overlapXY[i][j] (i < j) <=> no separation in x and y
        std::map<std::pair<int, int>, Variable> overlapXY;
        for(int i : vetOfStops[s])
        {
            for(int j : vetOfStops[s])
            {
                if(j <= i)
                    continue;
                Variable ov = mModel.AddBinaryVariable(std::format("ovXY_{}_{}_{}", s, i, j));
                const Variable dirs[4] = {Rel(s, i, j, RightY), Rel(s, i, j, LeftY),
                                          Rel(s, i, j, InFrontX), Rel(s, i, j, BehindX)};
                LinearExpression sum = ov;
                for(const Variable &d : dirs)
                {
                    sum += d;
                    mModel.AddLinearConstraint(ov + d <= 1);
                }
                mModel.AddLinearConstraint(sum >= 1);
                overlapXY.emplace(std::make_pair(i, j), ov);
            }
        }

        for(int i : vetOfStops[s])
        {
            for(int j : vetOfStops[s])
            {
                if(i == j)
                    continue;
                const ItemVars &vi = *mVars[s][i];
                const ItemVars &vj = *mVars[s][j];
                const Variable  ov = overlapXY.at({std::min(i, j), std::max(i, j)});
                const Variable  above = Rel(s, i, j, AboveZ);   // end_j(z) <= start_i(z)

                // Stacking impossible: i on j would exceed the height.
                if(mItems[i].Dz + mItems[j].Dz > mContainer.Dz)
                    continue;

                const bool forbidden = input.fragility && mItems[j].Fragility == Fragility::Fragile &&
                                       mItems[i].Fragility == Fragility::None;
                const std::string sfx = std::format("_{}_{}_{}", s, i, j);
                const LinearExpression gapZ = vi.z - vj.z - vj.H;   // >= 0 if above

                // Forcing: overlap and i above j and not support -> z_i >= end_j + 1
                Variable k = mModel.AddBinaryVariable("k" + sfx);
                if(forbidden)
                {
                    mModel.AddLinearConstraint(k >= ov + above - 1);
                    mModel.AddIndicatorConstraint(k, gapZ >= 1, false, "fragile" + sfx);
                    continue;
                }

                Variable sup = mModel.AddBinaryVariable("sup" + sfx);
                mSupport[s][(size_t)i * n + j] = sup;
                mModel.AddLinearConstraint(sup <= ov);
                mModel.AddLinearConstraint(sup <= above);
                mModel.AddIndicatorConstraint(sup, gapZ <= 0, false, "supAdj" + sfx);
                mModel.AddLinearConstraint(k >= ov + above - sup - 1);
                mModel.AddIndicatorConstraint(k, gapZ >= 1, false, "notAdj" + sfx);
            }
        }

        if(!input.support)
            continue;

        // On floor: f = 1 -> z = 0; f = 0 -> z >= 1
        for(int i : vetOfStops[s])
        {
            const ItemVars   &vi = *mVars[s][i];
            const std::string sfx = std::format("_{}_{}", s, i);
            Variable          f = mModel.AddBinaryVariable("floor" + sfx);
            mModel.AddIndicatorConstraint(f, vi.z <= 0, false, "floor1" + sfx);
            mModel.AddIndicatorConstraint(f, vi.z >= 1, true, "floor0" + sfx);

            LinearExpression supported;
            const int        areaI = mItems[i].Dx * mItems[i].Dy;
            for(int j : vetOfStops[s])
            {
                if(i == j || !mSupport[s][(size_t)i * n + j])
                    continue;

                const int       a = std::min(i, j), b = std::max(i, j);
                const ItemVars &va = *mVars[s][a];
                const ItemVars &vb = *mVars[s][b];
                const int       minArea = std::min(areaI, mItems[j].Dx * mItems[j].Dy);

                Variable xo = OverlapLength(mModel, s, a, b, AxisX, va, vb,
                                            std::min(MaxSize(mItems[a], AxisX), MaxSize(mItems[b], AxisX)),
                                            Rel(s, a, b, InFrontX), Rel(s, a, b, BehindX));
                Variable yo = OverlapLength(mModel, s, a, b, AxisY, va, vb,
                                            std::min(MaxSize(mItems[a], AxisY), MaxSize(mItems[b], AxisY)),
                                            Rel(s, a, b, RightY), Rel(s, a, b, LeftY));

                // usable <= overlap area (xo * yo), usable = 0 if j does not support i
                Variable u = mModel.AddContinuousVariable(0, minArea, std::format("uXY_{}_{}_{}", s, i, j));
                AddAreaUpper(u, xo, yo, std::format("areaXY_{}_{}_{}", s, i, j));
                mModel.AddLinearConstraint(u <= minArea * *mSupport[s][(size_t)i * n + j]);
                supported += u;
            }

            const double limit = std::ceil(mSupportArea * mItems[i].Dx * mItems[i].Dy);
            mModel.AddIndicatorConstraint(f, supported >= limit, true, "supArea" + sfx);
        }
    }
}

/// LIFO at the unloading stop s = pos_i: item i cannot be blocked by an item j of a later
/// stop (same rules as ContainerLoadingCP_MultDrop::CreateLifoSequence).
void Model2MILP::CreateLifo()
{
    for(int s = 0; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])
        {
            if(mItems[i].pos != s)
                continue;
            for(int j : vetOfStops[s])
            {
                if(mItems[j].pos <= s)
                    continue;

                auto r = [&](int dir) { return Rel(s, i, j, dir); };
                const std::string name = std::format("lifo_{}_{}_{}", s, i, j);

                if(input.mlifo && !input.removeFromShortSide)
                {
                    // belowAndNotSupport <= BelowZ, <= 1 - sup[j][i]
                    Variable bns = mModel.AddBinaryVariable("bns" + name);
                    mModel.AddLinearConstraint(bns <= r(BelowZ));
                    mModel.AddLinearConstraint(bns <= 1 - SupportOr0(s, j, i));
                    mModel.AddLinearConstraint(
                        r(RightY) + r(AboveZ) + bns + r(InFrontX) + r(BehindX) >= 1, name);
                }
                else if(!input.mlifo && input.removeFromShortSide)
                    mModel.AddLinearConstraint(r(InFrontX) + r(AboveZ) + r(LeftY) + r(RightY) >= 1,
                                               name);
                else if(!input.mlifo && !input.removeFromShortSide)
                    mModel.AddLinearConstraint(r(RightY) + r(AboveZ) + r(InFrontX) + r(BehindX) >= 1,
                                               name);
                else
                    mModel.AddLinearConstraint(r(BehindX) + r(AboveZ) + 1 - SupportOr0(s, j, i) +
                                                       r(LeftY) + r(RightY) >= 1,
                                               name);
            }
        }
    }
}

/// Axle weights at every stop (forces divided by g: in kg).
void Model2MILP::CreateAxleWeights()
{
    const double dCT = semiTrailer.distanceCargoSpaceTrailerAxle;
    const double dKT = semiTrailer.distanceKingpinTrailerAxle;
    const double dKR = semiTrailer.distanceKingpinRearAxle;

    for(int s = 0; s < numStops; ++s)
    {
        const std::string sfx = std::format("_{}", s);
        Variable fK = mModel.AddContinuousVariable(
            0, semiTrailer.maxMassRearAxle + semiTrailer.maxMassFrontAxle, "fK" + sfx);
        Variable fRA = mModel.AddContinuousVariable(0, semiTrailer.maxMassRearAxle, "fRA" + sfx);
        Variable fFA = mModel.AddContinuousVariable(0, semiTrailer.maxMassFrontAxle, "fFA" + sfx);
        Variable fTA = mModel.AddContinuousVariable(0, semiTrailer.maxMassTrailerAxle, "fTA" + sfx);

        LinearExpression sumM;
        double           sumF = 0.0;
        for(int i : vetOfStops[s])
        {
            const ItemVars &v = *mVars[s][i];
            // r_i = distance of the item centre to the trailer axle
            sumM += mItems[i].Weight * (dCT - v.x - 0.5 * v.L);
            sumF += mItems[i].Weight;
        }

        mModel.AddLinearConstraint(dKT * fK == sumM + (double)semiTrailer.massTrailer *
                                                          semiTrailer.distanceMassTrailerTrailerAxle,
                                   "EQ10" + sfx);
        mModel.AddLinearConstraint(semiTrailer.wheelBase * fFA ==
                                       dKR * fK + (double)semiTrailer.massTractor *
                                                      semiTrailer.distanceMassTractorRearAxle,
                                   "EQ12" + sfx);
        mModel.AddLinearConstraint(fRA == fK + (double)semiTrailer.massTractor - fFA, "fRA" + sfx);
        mModel.AddLinearConstraint(fTA == sumF + (double)semiTrailer.massTrailer - fK, "fTA" + sfx);
    }
}

/// Balanced loading at every stop: left = m / W * (max(0, c - y) - max(0, c - y - W)), with
/// c = container width / 2; left <= limit and total - left <= limit, limit = ceil(D * total).
void Model2MILP::CreateBalancedLoading()
{
    const double c = mContainer.Dy / 2.0;

    for(int s = 0; s < numStops; ++s)
    {
        LinearExpression sumLeft;
        double           total = 0.0;

        for(int i : vetOfStops[s])
        {
            const ItemVars   &v = *mVars[s][i];
            const std::string sfx = std::format("_{}_{}", s, i);
            total += mItems[i].Weight;

            // t = max(0, e): t >= e, z = 1 -> t <= e, z = 0 -> t <= 0
            auto maxZero = [&](const LinearExpression &e, const std::string &name) {
                Variable t = mModel.AddContinuousVariable(0, c, name);
                Variable z = mModel.AddBinaryVariable("z" + name);
                mModel.AddLinearConstraint(t >= e);
                mModel.AddIndicatorConstraint(z, t - e <= 0, false);
                mModel.AddIndicatorConstraint(z, t <= 0, true);
                return t;
            };
            Variable t0 = maxZero(c - v.y, "t0" + sfx);
            Variable t1 = maxZero(c - v.y - v.W, "t1" + sfx);

            Variable left = mModel.AddContinuousVariable(0, mItems[i].Weight, "left" + sfx);
            for(size_t o = 0; o < Orientations.size(); ++o)
            {
                auto [len, wid, hei] = mItems[i].DetermineDimensions(Orientations[o]);
                // left = m / W_o * (t0 - t1) if orientation o (two one-sided indicators: SCIP
                // does not accept equality indicators)
                const LinearExpression diff = left - (mItems[i].Weight / wid) * (t0 - t1);
                mModel.AddIndicatorConstraint(v.o[o], diff <= 0, false, std::format("leftU{}{}", o, sfx));
                mModel.AddIndicatorConstraint(v.o[o], diff >= 0, false, std::format("leftL{}{}", o, sfx));
            }
            sumLeft += left;
        }

        const double limit = std::ceil(input.balancedLoadingD * total);
        mModel.AddLinearConstraint(sumLeft <= limit, std::format("balLeft_{}", s));
        mModel.AddLinearConstraint(total - sumLeft <= limit, std::format("balRight_{}", s));
    }
}

/// Compactness at every stop: some item at x = 0; an item not at x = 0 has a left-supported
/// area (items j with end_j(x) in [start_i(x) - DifDistColision, start_i(x)], overlap in yz)
/// >= minLeftSupportArea * W * H.
void Model2MILP::CreateCompactness()
{
    for(int s = 0; s < numStops; ++s)
    {
        LinearExpression sumOnLeft;
        for(int i : vetOfStops[s])
        {
            const ItemVars   &vi = *mVars[s][i];
            const std::string sfx = std::format("_{}_{}", s, i);

            Variable pL = mModel.AddBinaryVariable("onLeft" + sfx);
            mModel.AddIndicatorConstraint(pL, vi.x <= 0, false, "onLeft1" + sfx);
            mModel.AddIndicatorConstraint(pL, vi.x >= 1, true, "onLeft0" + sfx);
            sumOnLeft += pL;

            LinearExpression leftArea;
            for(int j : vetOfStops[s])
            {
                if(i == j)
                    continue;
                const ItemVars   &vj = *mVars[s][j];
                const std::string sfxJ = std::format("_{}_{}_{}", s, i, j);
                const int a = std::min(i, j), b = std::max(i, j);
                const ItemVars &va = *mVars[s][a];
                const ItemVars &vb = *mVars[s][b];

                // lyz = 1 -> 0 <= start_i(x) - end_j(x) <= DifDistColision
                Variable lyz = mModel.AddBinaryVariable("leftYZ" + sfxJ);
                mModel.AddIndicatorConstraint(lyz, vi.x - vj.x - vj.L >= 0, false, "adj0" + sfxJ);
                mModel.AddIndicatorConstraint(lyz, vi.x - vj.x - vj.L <= DifDistColision, false,
                                              "adj1" + sfxJ);

                const int maxZ = std::min(mItems[a].Dz, mItems[b].Dz);
                const int maxY = std::min(MaxSize(mItems[a], AxisY), MaxSize(mItems[b], AxisY));
                Variable  zo = OverlapLength(mModel, s, a, b, AxisZ, va, vb, maxZ,
                                             Rel(s, a, b, AboveZ), Rel(s, a, b, BelowZ));
                Variable  yo = OverlapLength(mModel, s, a, b, AxisY, va, vb, maxY,
                                             Rel(s, a, b, RightY), Rel(s, a, b, LeftY));

                Variable u = mModel.AddContinuousVariable(0, maxZ * maxY, "uYZ" + sfxJ);
                AddAreaUpper(u, zo, yo, "areaYZ" + sfxJ);
                mModel.AddLinearConstraint(u <= maxZ * maxY * lyz);
                leftArea += u;
            }

            // Needed area depends on the orientation: ceil(ratio * W_o * Dz)
            LinearExpression needed;
            for(size_t o = 0; o < Orientations.size(); ++o)
            {
                auto [len, wid, hei] = mItems[i].DetermineDimensions(Orientations[o]);
                needed += std::ceil(mSupportAreaLeft * wid * hei) * vi.o[o];
            }

            if(!input.useTopItem)
                mModel.AddIndicatorConstraint(pL, leftArea - needed >= 0, true, "compact" + sfx);
            else
            {
                // top = 1 <=> no item on top of i; required if !onLeft and !top
                LinearExpression onTop;
                for(int t : vetOfStops[s])
                    if(t != i)
                        onTop += SupportOr0(s, t, i);
                Variable top = mModel.AddBinaryVariable("top" + sfx);
                mModel.AddLinearConstraint(onTop <= (double)n * (1 - top));
                mModel.AddLinearConstraint(onTop >= 1 - top);

                Variable req = mModel.AddBinaryVariable("compReq" + sfx);
                mModel.AddLinearConstraint(req >= 1 - pL - top);
                mModel.AddIndicatorConstraint(req, leftArea - needed >= 0, false, "compact" + sfx);
            }
        }
        mModel.AddLinearConstraint(sumOnLeft >= 1, std::format("minX_{}", s));
    }
}

/// min sum_{s >= 1} sum_{i on board at s} sum_d |p[s][i][d] - p[s-1][i][d]|
void Model2MILP::AddObjective()
{
    LinearExpression obj;
    for(int s = 1; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])
        {
            for(int d = 0; d < 3; ++d)
            {
                const LinearExpression diff = Start(*mVars[s][i], d) - Start(*mVars[s - 1][i], d);
                Variable dist = mModel.AddContinuousVariable(0, std::numeric_limits<double>::infinity(),
                                                             std::format("move{}_{}_{}", d, s, i));
                mModel.AddLinearConstraint(dist >= diff);
                mModel.AddLinearConstraint(dist >= -diff);
                obj += dist;
            }
        }
    }
    mModel.Minimize(obj);
}

MILPResult Model2MILP::Run(double timeLimit, int threads, bool log)
{
    MILPResult res;

    if(mSolver == math_opt::SolverType::kGurobi && !GurobiAvailable)
    {
        std::printf("Model2MILP: Gurobi not available (license), MILP not solved\n");
        res.status = "NO_GUROBI";
        return res;
    }

    math_opt::SolveArguments args;
    args.parameters.time_limit = absl::Seconds(timeLimit);
    args.parameters.enable_output = log;
    if(mSolver == math_opt::SolverType::kGurobi)
    {
        args.parameters.threads = threads;
        if(!mLinearProducts)   // quadratic areas: non-convex MIQCP
            args.parameters.gurobi.param_values["NonConvex"] = "2";
    }

    absl::StatusOr<math_opt::SolveResult> result = math_opt::Solve(mModel, mSolver, args);
    if(!result.ok())
    {
        std::cout << "Model2MILP: solve error: " << result.status() << "\n";
        res.status = "ERROR";
        return res;
    }

    std::ostringstream reason;
    reason << result->termination.reason;
    res.status = reason.str();
    res.time = absl::ToDoubleSeconds(result->solve_time());
    res.bound = result->termination.objective_bounds.dual_bound;
    res.infeasible = result->termination.reason == math_opt::TerminationReason::kInfeasible;
    res.feasible = result->has_primal_feasible_solution();

    if(!res.feasible)
        return res;

    res.objective = result->objective_value();
    const auto &val = result->variable_values();
    res.vetPos.assign(numStops, std::vector<Array<int, 4>>(n, Array<int, 4>{0, 0, 0, -1}));
    for(int s = 0; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])
        {
            const ItemVars &v = *mVars[s][i];
            Array<int, 4>  &p = res.vetPos[s][i];
            p[0] = (int)std::lround(val.at(v.x));
            p[1] = (int)std::lround(val.at(v.y));
            p[2] = (int)std::lround(val.at(v.z));
            for(size_t o = 0; o < v.o.size(); ++o)
                if(val.at(v.o[o]) > 0.5)
                    p[3] = (int)o;
        }
    }
    return res;
}

bool Model2MILP::ExportModel(const std::string &fileName) const
{
    const math_opt::ModelProto proto = mModel.ExportModel();
    if(!fileName.ends_with(".lp"))
    {
        std::printf("Model2MILP: only .lp export (MPS has no indicator/quadratic constraints "
                    "in MathOpt): %s\n", fileName.c_str());
        return false;
    }

    // MathOpt's LP writer has no quadratic constraints: write the model without them, then add
    // them in Gurobi's LP syntax ("name: +1 u + [ -1 x * y ] <= 0") before "Bounds".
    math_opt::ModelProto noQuad = proto;
    noQuad.clear_quadratic_constraints();
    absl::StatusOr<std::string> text = math_opt::ModelProtoToLp(noQuad);
    if(!text.ok())
    {
        std::cout << "Model2MILP: cannot export " << fileName << ": " << text.status() << "\n";
        return false;
    }

    // Variable id -> name
    std::map<int64_t, std::string> varName;
    for(int k = 0; k < proto.variables().ids_size(); ++k)
        varName[proto.variables().ids(k)] = proto.variables().names(k);

    std::string quad;
    for(const auto &[id, qc] : proto.quadratic_constraints())
    {
        std::string line = std::format(" {}:", qc.name().empty() ? std::format("qc{}", id) : qc.name());
        for(int k = 0; k < qc.linear_terms().ids_size(); ++k)
            line += std::format(" {:+.17g} {}", qc.linear_terms().values(k), varName.at(qc.linear_terms().ids(k)));
        line += " + [";
        const auto &qt = qc.quadratic_terms();
        for(int k = 0; k < qt.row_ids_size(); ++k)
        {
            const std::string &a = varName.at(qt.row_ids(k));
            const std::string &b = varName.at(qt.column_ids(k));
            line += qt.row_ids(k) == qt.column_ids(k)
                        ? std::format(" {:+.17g} {} ^ 2", qt.coefficients(k), a)
                        : std::format(" {:+.17g} {} * {}", qt.coefficients(k), a, b);
        }
        line += " ]";
        const double lb = qc.lower_bound(), ub = qc.upper_bound();
        if(std::isfinite(ub))
            quad += line + std::format(" <= {:.17g}\n", ub);
        if(std::isfinite(lb))
            quad += line.substr(0, line.find(':')) + "_lb" + line.substr(line.find(':')) +
                    std::format(" >= {:.17g}\n", lb);
    }

    // Unnamed constraints are written as "_", "__1", ... (linear and indicator constraints
    // separately: duplicated names) -> unique names r0, r1, ...
    std::istringstream in(*text);
    std::ostringstream out;
    std::string        line;
    bool               inRows = false;
    int                unnamed = 0;
    while(std::getline(in, line))
    {
        if(line.starts_with("Subject to"))
            inRows = true;
        else if(line.starts_with("Bounds"))
        {
            out << quad;
            inRows = false;
        }
        else if(inRows && line.starts_with(" _"))
        {
            const size_t colon = line.find(':');
            if(colon != std::string::npos)
                line = std::format(" r{}", unnamed++) + line.substr(colon);
        }
        out << line << "\n";
    }

    std::ofstream file(fileName);
    if(!file)
    {
        std::printf("Model2MILP: cannot open %s\n", fileName.c_str());
        return false;
    }
    file << out.str();
    std::printf("Model2MILP: model written to %s (%d quadratic constraints)\n", fileName.c_str(),
                (int)proto.quadratic_constraints_size());
    return true;
}

MILPResult Model2MILP::Solve(double timeLimit, int threads, bool log)
{
    return Run(timeLimit, threads, log);
}

MILPResult Model2MILP::CheckLoading(const std::vector<Array<int, 4>> &vetPos,
                                    double                            timeLimit,
                                    int                               threads,
                                    bool                              log)
{
    // The same loading at every stop.
    for(int s = 0; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])
        {
            const ItemVars &v = *mVars[s][i];
            const auto     &p = vetPos[i];
            mModel.set_lower_bound(v.x, p[0]);
            mModel.set_upper_bound(v.x, p[0]);
            mModel.set_lower_bound(v.y, p[1]);
            mModel.set_upper_bound(v.y, p[1]);
            mModel.set_lower_bound(v.z, p[2]);
            mModel.set_upper_bound(v.z, p[2]);
            for(size_t o = 0; o < v.o.size(); ++o)
            {
                const double val = (int)o == p[3] ? 1.0 : 0.0;
                mModel.set_lower_bound(v.o[o], val);
                mModel.set_upper_bound(v.o[o], val);
            }
        }
    }

    MILPResult res = Run(timeLimit, threads, log);

    if(res.infeasible && mSolver == math_opt::SolverType::kGurobi)
    {
        math_opt::ComputeInfeasibleSubsystemArguments args;
        args.parameters.time_limit = absl::Seconds(timeLimit);
        args.parameters.threads = threads;
        if(!mLinearProducts)   // quadratic areas: non-convex MIQCP
            args.parameters.gurobi.param_values["NonConvex"] = "2";
        auto iis = math_opt::ComputeInfeasibleSubsystem(mModel, math_opt::SolverType::kGurobi, args);
        if(iis.ok())
            std::cout << "Model2MILP: infeasible subsystem:\n" << iis->infeasible_subsystem << "\n";
        else
            std::cout << "Model2MILP: IIS error: " << iis.status() << "\n";
    }

    return res;
}

} // namespace Model2MILP_NS
