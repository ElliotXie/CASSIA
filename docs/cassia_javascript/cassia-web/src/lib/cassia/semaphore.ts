/** Limits how many tasks run at the same time. */
export class Semaphore {
  private running = 0
  private waiting: (() => void)[] = []

  constructor(private readonly max: number) {}

  acquire(): Promise<void> {
    return new Promise(resolve => {
      if (this.running < this.max) {
        this.running++
        resolve()
      } else {
        this.waiting.push(resolve)
      }
    })
  }

  release() {
    const next = this.waiting.shift()
    if (next) next() // The slot passes on, so the count stays the same
    else this.running--
  }
}
