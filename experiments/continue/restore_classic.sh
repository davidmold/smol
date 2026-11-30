#!/bin/bash
# Stream big/classic_400x300 from S3 into aida:~/smol/runs/big/, checking the tar's SHA-256 against the manifest.
set -o pipefail
want=8e12125cc14891e80f18d302f7b19004c3bdd252dcc5cd1732fa87fe9254e50d
aws --profile lantic s3 cp s3://lantic-smol-archive/runs/big/classic_400x300.tar - \
  | tee >(sha256sum | cut -d' ' -f1 > sha.txt) \
  | ssh aida "tar -C ~/smol/runs/big -xf -" && sleep 2
got=$(cat sha.txt); echo "sha $got"; [ "$got" = "$want" ] && echo RESTORE_OK || echo RESTORE_SHA_MISMATCH
