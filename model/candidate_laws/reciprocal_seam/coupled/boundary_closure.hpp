#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

// Observer dependency certificate for one closed generation of the current
// Book with one potential request per native edge, not for arbitrary arrivals.
class BoundaryClosure {
public:
    using Id = std::uint32_t;
    using Row = std::array<Id, 3>;
    static constexpr Id outside = std::numeric_limits<Id>::max();

    BoundaryClosure(const Row* peer, std::size_t owners) :
        peer_(peer), owners_(owners), dirty_(owners, 0) {
        if (!peer || !owners || owners >= outside)
            throw std::invalid_argument("Invalid finite carrier size");
        for (std::size_t n = 0; n < owners; ++n) {
            bool boundary = false;
            for (Id other : peer_[n]) {
                if (other == outside) boundary = true;
                else if (other >= owners) throw std::out_of_range("Corrupt native neighbour index");
            }
            if (!boundary) continue;
            dirty_[n] = 1;
            for (Id other : peer_[n])
                if (other != outside) dirty_[other] = 1;
        }
    }

    // Before a phase with omitted encounters, mark every represented owner
    // within max_diameter graph edges from the exterior. The supplied bound
    // must include every read, route, write and authority footprint of every
    // omitted transaction. Use zero only when the batch provably has none.
    void mark_missing_reach(std::size_t max_diameter) {
        if (!max_diameter) return;
        std::vector<std::uint8_t> seen(owners_, 0);
        std::vector<Id> frontier, next;
        for (std::size_t n = 0; n < owners_; ++n) {
            for (Id neighbour : peer_[n]) {
                if (neighbour == outside) {
                    seen[n] = dirty_[n] = 1;
                    frontier.push_back(static_cast<Id>(n));
                    break;
                }
            }
        }
        for (std::size_t hop = 1; hop < max_diameter && !frontier.empty(); ++hop) {
            next.clear();
            for (Id at : frontier) {
                for (Id n : peer_[at]) {
                    if (n == outside || seen[n]) continue;
                    seen[n] = dirty_[n] = 1;
                    next.push_back(n);
                }
            }
            frontier.swap(next);
        }
    }

    // Call in the genuine Book order for every inside-inside gateway,
    // including quiet, refused and abstaining receipts. The conservative
    // footprint here includes shared read supports for grant ordering.
    bool gateway(Id a, Id b) {
        if (a >= owners_ || b >= owners_) throw std::out_of_range("Nonlocal gateway");
        std::array<Id, 8> footprint = {
            a, b, peer_[a][0], peer_[a][1], peer_[a][2],
            peer_[b][0], peer_[b][1], peer_[b][2]};
        ++booked_;
        return apply(footprint.begin(), footprint.end());
    }

    // Call for each later probe, flight, branch, clock setting or publication
    // with its complete list of source and destination owners. Shared grant
    // dependencies are writes to the authority resources for this bound.
    template<class Iterator>
    bool apply(Iterator first, Iterator last) {
        bool tainted = false;
        for (Iterator p = first; p != last; ++p) {
            Id id = *p;
            if (id != outside && id >= owners_) throw std::out_of_range("Corrupt footprint");
            if (id == outside || dirty_[id]) tainted = true;
        }
        if (tainted)
            for (Iterator p = first; p != last; ++p)
                if (*p != outside) dirty_[*p] = 1;
        ++events_;
        return !tainted;
    }

    bool clean(Id owner) const { return dirty_.at(owner) == 0; }
    std::size_t events() const { return events_; }
    std::size_t booked() const { return booked_; }

private:
    const Row* peer_;
    std::size_t owners_;
    std::vector<std::uint8_t> dirty_;
    std::size_t events_ = 0, booked_ = 0;
};
