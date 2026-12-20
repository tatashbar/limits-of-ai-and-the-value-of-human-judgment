# Final replication checks

Run `sh replicate.sh` from the top folder of the code. This builds the six earlier modules before these checks. To run just this directory against existing outputs, use the following from that same folder.

```sh
for task in identification dynamics robust discovery feedback integration private_audit verify_private
do
    python3 -B "replication/final/$task.py" || exit 1
done
```

All programs use standard-library Python. Keep assertions enabled. No estimator is fitted to administrative records. The synthetic instances, parameters, decision rules and targets are in the source.

| Script | Purpose |
| --- | --- |
| identification.py | Rebuild the four-cell restrictions, small releases, exact evidence menus, power calculations, pooled caps and two reversal constructions. |
| dynamics.py | Reconstruct the pilot, support, fees, timing, public commitments, objective comparisons and the public-record sharp set. |
| robust.py | Check the supplied strategies and adverse laws in replication/r2/results using a separate payoff calculation, polynomial signs and sign-purchase mixtures. |
| discovery.py | Solve the investigation from primitives and check separate versus pooled nonresponse and shared versus fresh data errors. |
| feedback.py | Reconstruct active records and solve the discounted accounts with a separate linear system. Test changes in petition standing, certificate duration and the price of tracing. |
| integration.py | Derive the two-cause frontier without reading the production results. Check both field premiums, deterministic audit ranges, and private solutions at zero and .20. Indices within this independent script start at zero. |
| private_audit.py | Construct the 55 by 47 game from the informed plans in replication/revisions/results/audit.json. Reuse the exact matrix game solver in replication/drift.py. Write results/private_audit.json. |
| verify_private.py | Revalue each plan using the charter accounts. Verify the ten supporting lines at their interval endpoints. Reconstruct all pairs and columns and check the upper and lower certificates without calling the matrix game solver. |

## Reading the private design certificate

All fractions are exact. Lines are stored as (payoff at t=1, payoff at t=0) because the underlying model orders causes 0 then 1. Plan indices in the certificate and the paper start at one. The corresponding policy tree is the last element of each row in the earlier audit.json file under pieces.

* Each segment stores the left price, right price, purchase probability, regret intercept and ministry strategy. At the listed endpoints either adjacent strategy works. The last row remains optimal for all prices above one by the endpoint lower bound.
* A strategy contains rows of the form [first index, second index, probability, cutoff]. A null cutoff means no purchase. At a numeric cutoff use the first plan below or at the cutoff and the second above it.
* Each certificate supplies the price, optimized regret, probability of purchase, strategy and an adverse frequency distribution. The certificate at .20 is additional to the price knots. The independently reconstructed plans in integration.py may break ties differently.
* For a further nonnegative fee, from the top folder of the code run the following. Pass a decimal string or a rational string, so input conversion introduces no binary floating-point rounding.

```sh
(cd replication/final && python3 -B -c "from private_audit import run; print(run('1/5'))")
```

The finite game prices exact population answers. The overlap argument at the end of Appendix F.6 is analytical. Set the purchase probability to any positive value no greater than the smaller of the two endpoint slacks divided by one plus twice the overlap radius, using the two inner endpoints specified there. The calculation assumes the district law is fixed before the private purchase draw.
