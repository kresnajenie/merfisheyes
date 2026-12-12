# The pipeline image in CI

[`.github/workflows/worker.yml`](../../.github/workflows/worker.yml) runs
when a change touches the preparation pipeline (`worker/`, `scripts/`,
`docs/specs/`, `tests/python/`, the tiny fixtures).

| Job | When | What it shows |
|---|---|---|
| **Build the image and test the pipeline inside it** | every such pull request, and merges to `develop` | The worker image builds (its last step runs `prepare.py --help`, so a file or package missing from the image stops the build); `tests/python` passes on the image's own `scripts/` with the packages pinned in `scripts/requirements.txt`; the copy of `scripts/` the MCP package publishes (`bundle-python.mjs`) starts with those packages |
| **Tiled shapes beside the spatialdata reference** | same | `prepare_folder.write_shapes` writes the element the RFC 4 branch of `spatialdata` writes, and that library's reader queries ours (`tests/python/test_tiled_shapes.py`, which is skipped wherever the branch is not installed) |
| **Push to staging and run one job on Fargate** | merges to `develop`, once the role below exists | The image is pushed to `merfisheyes-worker-staging:one-pipeline` (the tag `merfisheyes-ingest-staging` runs) and as `one-pipeline-<commit>`; the tiny MERSCOPE export goes through a real Fargate job as dataset `ds_ci_smoke`, and the `stats.json` it writes names this commit |

Not done from CI: the production image (`merfisheyes-worker:latest`,
[README](README.md#12-deploying-a-worker-code-change)), publishing the MCP package, and
runs on real exports (`MERFISHEYES_XENIUM`, gigabytes).

## To go back on staging

Every pushed commit keeps its own tag. Point `one-pipeline` at an earlier
one without pulling it:

```bash
REPO=merfisheyes-worker-staging
aws ecr batch-get-image --repository-name $REPO --image-ids imageTag=one-pipeline-<commit> \
  --output json | jq -j '.images[0].imageManifest' > manifest.json
aws ecr put-image --repository-name $REPO --image-tag one-pipeline --image-manifest file://manifest.json
```

## Setting up the staging job (once, by an AWS admin)

The job assumes a role through GitHub's OIDC token; no AWS keys are stored
in GitHub. Until the repository variable `AWS_STAGING_DEPLOY_ROLE` is set,
the job is skipped and the other two run as usual.

```bash
export ACCOUNT_ID=$(aws sts get-caller-identity --query Account --output text)
export REGION=us-west-2

# 1. GitHub as an identity provider (skip when the account has it already:
#    aws iam list-open-id-connect-providers)
aws iam create-open-id-connect-provider \
  --url https://token.actions.githubusercontent.com --client-id-list sts.amazonaws.com

# 2. A role only this repository's develop branch can assume
cat > trust.json <<EOF
{
  "Version": "2012-10-17",
  "Statement": [{
    "Effect": "Allow",
    "Principal": {"Federated": "arn:aws:iam::$ACCOUNT_ID:oidc-provider/token.actions.githubusercontent.com"},
    "Action": "sts:AssumeRoleWithWebIdentity",
    "Condition": {
      "StringEquals": {
        "token.actions.githubusercontent.com:aud": "sts.amazonaws.com",
        "token.actions.githubusercontent.com:sub": "repo:kresnajenie/merfisheyes:ref:refs/heads/develop"
      }
    }
  }]
}
EOF
aws iam create-role --role-name merfisheyes-ci-staging --assume-role-policy-document file://trust.json

# 3. What it may do: push to the staging repository, put the tiny raw files
#    and read the result of one dataset, submit and watch the staging job
cat > policy.json <<EOF
{
  "Version": "2012-10-17",
  "Statement": [
    {"Effect": "Allow", "Action": "ecr:GetAuthorizationToken", "Resource": "*"},
    {"Effect": "Allow",
     "Action": ["ecr:BatchCheckLayerAvailability", "ecr:BatchGetImage", "ecr:GetDownloadUrlForLayer",
                "ecr:InitiateLayerUpload", "ecr:UploadLayerPart", "ecr:CompleteLayerUpload", "ecr:PutImage"],
     "Resource": "arn:aws:ecr:$REGION:$ACCOUNT_ID:repository/merfisheyes-worker-staging"},
    {"Effect": "Allow", "Action": "s3:PutObject",
     "Resource": "arn:aws:s3:::merfisheyes-staging/raw/ds_ci_smoke/*"},
    {"Effect": "Allow", "Action": "s3:GetObject",
     "Resource": "arn:aws:s3:::merfisheyes-staging/datasets/ds_ci_smoke/*"},
    {"Effect": "Allow", "Action": "batch:SubmitJob",
     "Resource": ["arn:aws:batch:$REGION:$ACCOUNT_ID:job-queue/merfisheyes-ingest",
                  "arn:aws:batch:$REGION:$ACCOUNT_ID:job-definition/merfisheyes-ingest-staging",
                  "arn:aws:batch:$REGION:$ACCOUNT_ID:job-definition/merfisheyes-ingest-staging:*"]},
    {"Effect": "Allow", "Action": "batch:DescribeJobs", "Resource": "*"}
  ]
}
EOF
aws iam put-role-policy --role-name merfisheyes-ci-staging --policy-name staging-deploy \
  --policy-document file://policy.json

# 4. Tell the workflow
gh variable set AWS_STAGING_DEPLOY_ROLE --body "arn:aws:iam::$ACCOUNT_ID:role/merfisheyes-ci-staging"
```

The job queue is the one production uses, so the smoke input stays tiny
(four CSVs, 64 KB). `ds_ci_smoke` is written over on every run: the worker
clears `datasets/ds_ci_smoke/` before it uploads, and the raw files are put
again under the same names.
