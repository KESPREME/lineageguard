# Custodian transition (not run)

These steps replace the custom LGAGE1 framing with standard `age` once Dr. A Robert Singh (or a nominated lab member who does not develop models or prompts) has consented and an `age1…` public key has been checked out of band.

Stage 3 does not run them. `data/custodian/seal.key` stays where it is. The real folds stay on the symmetric seal.

1. The custodian generates a key with `age-keygen` on a machine the developers do not use, and sends only the `age1…` recipient.
2. A developer writes that recipient to `config/custodian_recipient.txt` and records the out-of-band check (who read the key back, and when).
3. `scripts/custodian_canary.py` encrypts a throwaway payload to that recipient and decrypts it with a throwaway identity. It refuses the real `seal.key`.
4. `scripts/custodian_reseal.py` re-seals the real folds to the recipient, with a fresh commitment salt inside the age payload, and writes the new hashes.
5. The script prints the hashes. Publishing them is a separate human step.
6. `scripts/custodian_shred_seal_key.py` shreds `data/custodian/seal.key` and appends `logs/key_retirement.jsonl`. It refuses to run in the same command as the re-seal.
7. After the hashes are published and the key is shredded, tag Freeze 1 final. `freeze1-rc1` is not that tag.

Every script requires both `config/custodian_recipient.txt` (one `age1` recipient) and the flag `--i-have-custodian-confirmation`. Without both, the script exits before reading a sealed file.
