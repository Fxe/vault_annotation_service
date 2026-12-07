# Vault Annotation Service

Protein function annotation service for vault

## Stack

- **Python**
- **FastAPI**: REST API
- **CORS**: enabled for browser clients

`/api/v1/proteins/{protein_hash}`
`/api/v1/proteins/{protein_hash}/annotations`
# this task searchs for annotation in our annotation_quality stack
`/api/v1/proteins/{protein_hash}/annotations/<method>`


`/api/v1/proteins/{protein_hash}/annotations/<method>/run` should return a job id and must follow the following rule

2 users simulatneoussly send 4k proteins to annotate it should have a barrier to allow a single request go through, check which proteins are missing annotation and sends to the stack. if stack > 4k proteins launches a job to run it can consumes. if waiting for 4k proteins more than 1 min also launches a job and consumes the entire stack. Why the barrier ? if second user has 5k proteins but the first user already sent to the stack to run we do not launch a job with the same proteins that will have result soon. Then we collect all proteins which `/api/v1/proteins/{protein_hash}/annotations/<method>`