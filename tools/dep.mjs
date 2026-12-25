// 이미지·브라우저 도구를 찾는다. 이 폴더에 없으면 NPM_TOOLS가 가리키는 곳에서 찾는다.
import { createRequire } from 'node:module';
export const dep = async (n) => { try { return await import(n); } catch { return createRequire(`${process.env.NPM_TOOLS || '/opt/npm-tools/node_modules'}/`)(n); } };
