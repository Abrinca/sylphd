// A timer for batch.js: browsers slow down the timers of a page in a background tab, not a worker's.
self.onmessage = ({ data: ms }) => setTimeout(() => self.postMessage(null), ms);
